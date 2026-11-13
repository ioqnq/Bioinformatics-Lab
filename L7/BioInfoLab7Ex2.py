'''
Use a random DNA sequence in which you inser inverted repeats in order to simulate different transposomes.
This way you will know what to expect ???. The minimum distance between the inverted repeats composing the
transposome should be of 10 letters. The inverted repeats should be generates by yourself at choice. Take
into consideration the following cases:

1.   *Overlapping* transposomes
2.   *Nested/Englued/Matryoshka* transposomes
3.   *Normal* situation in which transposomes are positioned one after the other

Output:
Position of each transposome inside the sequence and its length.
'''

import random

BASES = ["A", "T", "C", "G"]


def random_dna(length: int) -> str:
    return "".join(random.choices(BASES, k=length))


def reverse_complement(seq: str) -> str:
    mapping = str.maketrans("ATCG", "TAGC")
    return seq.translate(mapping)[::-1]


def build_transposon(ir_seq: str, internal_len: int = 15) -> tuple[str, str]:
    internal_len = max(internal_len, 10)
    ir_right = reverse_complement(ir_seq)
    internal = random_dna(internal_len)
    full_transposon = ir_seq + internal + ir_right
    return full_transposon, ir_right


def generate_simulated_sequence(seed: int = 42) -> tuple[str, list[dict]]:
    random.seed(seed)

    ir1 = "GCATAC"  # normal
    ir2 = "TTCGGA"
    ir3 = "CCTAGG"  # nested
    ir4 = "AGTCAT"
    ir5 = "TGACGA"  # overlapping
    ir6 = "CGATTC"

    # normal
    t1_seq, _ = build_transposon(ir1, internal_len=12)
    t2_seq, _ = build_transposon(ir2, internal_len=14)

    # nested
    t4_seq, _ = build_transposon(ir4, internal_len=10)
    t3_internal = random_dna(10) + t4_seq + random_dna(10)
    t3_seq = ir3 + t3_internal + reverse_complement(ir3)

    # overlapping
    ir5_r = reverse_complement(ir5)
    ir6_r = reverse_complement(ir6)
    overlap_block = (
            ir5
            + random_dna(10)
            + ir6
            + random_dna(12)
            + ir5_r
            + random_dna(10)
            + ir6_r
    )

    # assemble whole sequence
    spacer1 = random_dna(20)
    spacer2 = random_dna(20)
    spacer3 = random_dna(20)

    dna_sequence = (
            spacer1
            + t1_seq
            + spacer2
            + t2_seq
            + spacer3
            + t3_seq
            + spacer1
            + overlap_block
            + spacer2
    )

    return dna_sequence


def detect_transposomes(dna_seq: str, min_ir_len: int = 6, min_distance: int = 10) -> list[dict]:
    detections = []
    n = len(dna_seq)

    for i in range(n - min_ir_len):
        ir_left = dna_seq[i: i + min_ir_len]
        target_ir_right = reverse_complement(ir_left)

        # look for complement
        min_start = i + min_ir_len + min_distance
        for j in range(min_start, n - min_ir_len + 1):
            if dna_seq[j: j + min_ir_len] == target_ir_right:
                start_pos = i
                end_pos = j + min_ir_len
                length = end_pos - start_pos
                detections.append({
                    "start": start_pos,
                    "end": end_pos,
                    "length": length,
                    "ir_left": ir_left,
                    "ir_right": target_ir_right,
                    "spacer_len": j - (i + min_ir_len)
                })

    # sort by start position
    detections.sort(key=lambda x: x["start"])
    return detections


def classify_configurations(hits: list[dict]) -> list[str]:
    # classifies spatial relationships between pairs of detected transposomes
    classifications = []
    num_hits = len(hits)

    for i in range(num_hits):
        for j in range(i + 1, num_hits):
            tA = hits[i]
            tB = hits[j]

            # normal
            if tA["end"] <= tB["start"]:
                rel = "Normal (Sequential)"
            # nested
            elif tA["start"] <= tB["start"] and tB["end"] <= tA["end"]:
                rel = f"Nested/Engulfed (T{i + 1} engulfs T{j + 1})"
            # overlapping
            elif tA["start"] < tB["start"] < tA["end"] < tB["end"]:
                rel = f"Overlapping (T{i + 1} and T{j + 1} overlap)"
            else:
                rel = "Complex / Other"

            classifications.append(
                f"T{i + 1} [{tA['start']}:{tA['end']}] vs T{j + 1} [{tB['start']}:{tB['end']}] -> {rel}")

    return classifications


if __name__ == "__main__":
    dna_seq = generate_simulated_sequence(seed=101)

    print(f"\nGenerated DNA Sequence (Length: {len(dna_seq)} bp)")
    for idx in range(0, len(dna_seq), 60):
        print(f"{idx:03d}: {dna_seq[idx:idx + 60]}")

    detected_hits = detect_transposomes(dna_seq, min_ir_len=6, min_distance=10)

    print(f"\nDetected transposomes (Total Hits: {len(detected_hits)}):")
    print(f"  {'ID':<6} {'Start':<8} {'End':<8} {'Length':<10} {'IR Left':<10} {'IR Right (RC)':<15}")
    for idx, hit in enumerate(detected_hits, 1):
        print(
            f"  T{idx:<5} {hit['start']:<8} {hit['end']:<8} {hit['length']:<10} "
            f"{hit['ir_left']:<10} {hit['ir_right']:<15}"
        )

    # classify relationships (normal/nested/engulfed/overlapping) between detected transposomes
    print("\nRelationships:")
    relationships = classify_configurations(detected_hits)
    for rel in relationships:
        print(f"{rel}")

