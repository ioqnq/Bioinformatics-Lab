'''
Based on Exercice 1 from the first hour.
'''

import glob
import gzip
import os
import numpy as np
from Bio import SeqIO

NUCLEOTIDES = ["A", "C", "G", "T"]
BG_PROB = 0.25
ZERO_SCORE_FLOOR = -20.0


def build_pwm_from_alignment(
    aligned_seqs,
    bg_prob=BG_PROB,
    zero_score_floor=ZERO_SCORE_FLOOR,
):
    motif_len = len(aligned_seqs[0])
    if any(len(s) != motif_len for s in aligned_seqs):
        raise ValueError("All aligned motif sequences must have the same length.")

    n_seqs = len(aligned_seqs)
    counts = np.zeros((4, motif_len), dtype=int)

    for seq in aligned_seqs:
        seq_upper = seq.upper()
        for col_idx, base in enumerate(seq_upper):
            row_idx = NUCLEOTIDES.index(base)
            counts[row_idx, col_idx] += 1

    probs = counts / n_seqs

    floor_prob = bg_prob * np.exp(zero_score_floor)
    effective_probs = np.where(probs > 0, probs, floor_prob)
    log_likelihoods = np.log(effective_probs / bg_prob)

    return counts, probs, log_likelihoods


def print_matrices(counts, probs, log_likelihoods):
    motif_len = counts.shape[1]
    cols = list(range(1, motif_len + 1))

    print("Count matrix:")
    print("   " + "   ".join(f"{c:>1}" for c in cols))
    for i, base in enumerate(NUCLEOTIDES):
        print(f"{base}  " + "   ".join(f"{v:>1d}" for v in counts[i]))

    print("Probability matrix:")
    print("      " + "      ".join(f"{c:>1}" for c in cols))
    for i, base in enumerate(NUCLEOTIDES):
        print(f"{base}  " + "  ".join(f"{v:5.3f}" for v in probs[i]))

    print("Log-likelihood matrix:")
    print("\t".join(str(c) for c in cols))
    for i, base in enumerate(NUCLEOTIDES):
        formatted = [f"{v:.3f}" if np.isfinite(v) else "-inf" for v in log_likelihoods[i]]
        print(f"{base}\t" + "\t".join(formatted))


def resolve_fasta_path(path_or_prefix):
    if os.path.exists(path_or_prefix):
        return path_or_prefix
    matches = sorted(glob.glob(path_or_prefix + "*"))
    if matches:
        return matches[0]
    raise FileNotFoundError(f"Could not find FASTA file matching: {path_or_prefix}")


def score_fasta_with_pwm(fasta_path, log_likelihoods, step_size=1, one_based=True, top_n=10):
    resolved_path = resolve_fasta_path(fasta_path)
    window_size = log_likelihoods.shape[1]
    base_to_row = {b: idx for idx, b in enumerate(NUCLEOTIDES)}
    hits = []
    total_windows = 0

    opener = (
        (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace"))
        if str(resolved_path).endswith(".gz")
        else (lambda p: open(p, "r", encoding="utf-8", errors="replace"))
    )

    with opener(resolved_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            seq = str(record.seq).upper()
            seq_len = len(seq)

            for i in range(0, seq_len - window_size + 1, step_size):
                window = seq[i : i + window_size]
                if any(ch not in base_to_row for ch in window):
                    continue

                total_windows += 1
                score = sum(
                    log_likelihoods[base_to_row[window[pos]], pos]
                    for pos in range(window_size)
                )
                pos_out = i + 1 if one_based else i
                hits.append((pos_out, window, float(score), record.id))

    hits.sort(key=lambda item: item[2], reverse=True)
    return total_windows, hits[:top_n], hits


example_aligned_motifs = [
    "TACCCAAGCTG",
    "TGTGCAAGCGG",
    "TTTGCATGCGG",
    "TGCCCATGCTG",
    "TGCGCAAGCTG",
    "TTCGCAAGCAG",
    "TAACCATGCAG",
]

fasta_file = "/content/GCF_029882485.1_ASM2988248v1_genomic"

counts, probs, llm = build_pwm_from_alignment(
    example_aligned_motifs,
    zero_score_floor=-20.0,
)
print_matrices(counts, probs, llm)

total_windows, top_hits, _ = score_fasta_with_pwm(fasta_file, llm, top_n=10)
print(f"Scored {total_windows:,} windows")
for pos, window, score, rec_id in top_hits:
    print(f"pos {pos:>9,}  {window}  score = {score:.3f}  ({rec_id})")