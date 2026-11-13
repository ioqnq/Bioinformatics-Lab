'''
Take an arbitrary DNA sequence from NCBI (either a bacterial genome or a viral genome to use 5 restriction enzymes (enzyme name, recognized sequence, cleavage site))

Name       Sequence to    The two parts after cut
           look for

EcoRI      5'GAATTC       5'---G      🔻    AATTC---3'
           3'CTTAAG       3'---CTTAA  🔺    G---5'

BamH1      5'GGATCC       5'---G      🔻    GATCC---3'
           3'CCTAGG       3'---GCTAG  🔺    G---5'

HindIII    5'AAGCTT       5'---A      🔻    AGCTT---3'
           3'TTCGAA       3'---TTCGA  🔺    A---5'

Tagl       5'TCGA         5'---T      🔻    CGA---3'
           3'AGCT         3'---AGC    🔺    T---5'


 Input: recognised sequence any restriction enzyme a DNA to be digested

 Output:
 1. No. of cleavages any restriction enzyme
 2. cleavages psoitions & length
 '''

import urllib.request
import random

RESTRICTION_ENZYMES = {
    "EcoRI": {"site": "GAATTC", "top_cut": 1, "bot_cut": 5},  # 5'-G^AATTC-3'
    "BamHI": {"site": "GGATCC", "top_cut": 1, "bot_cut": 5},  # 5'-G^GATCC-3'
    "HindIII": {"site": "AAGCTT", "top_cut": 1, "bot_cut": 5},  # 5'-A^AGCTT-3'
    "TaqI": {"site": "TCGA", "top_cut": 1, "bot_cut": 3},  # 5'-T^CGA-3'
    "HaeIII": {"site": "GGCC", "top_cut": 2, "bot_cut": 2},  # 5'-GG^CC-3'
}


def get_complement(dna_seq: str) -> str:
    mapping = str.maketrans("ATCGatcg", "TAGCtagc")
    return dna_seq.translate(mapping)


def fetch_ncbi_sequence(accession: str = "NC_001416.1") -> str:
    # get sequence from NCBI
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={accession}&rettype=fasta&retmode=text"

    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, timeout=5) as response:
        lines = response.read().decode('utf-8').splitlines()
        seq = "".join(line.strip() for line in lines if not line.startswith(">")).upper()
        return seq[:2500]  # take first 2500 bp for demonstration


def find_cleavage_sites(dna_seq: str, enzyme_name: str) -> list[dict]:
    info = RESTRICTION_ENZYMES[enzyme_name]
    site = info["site"]
    top_offset = info["top_cut"]
    bot_offset = info["bot_cut"]

    cut_records = []
    # find first match of DNA sequence
    pos = dna_seq.find(site)

    while pos != -1:
        top_cut_pos = pos + top_offset
        bot_cut_pos = pos + bot_offset
        cut_records.append({
            "enzyme": enzyme_name,
            "site_start": pos,
            "site_seq": site,
            "top_cut": top_cut_pos,
            "bot_cut": bot_cut_pos
        })
        pos = dna_seq.find(site, pos + 1)

    return cut_records


def digest_dna(dna_seq: str, enzyme_names: list[str]) -> dict:
    all_cuts = []
    for name in enzyme_names:
        all_cuts.extend(find_cleavage_sites(dna_seq, name))

    # sort so we can cut in order (left to right) instead of jumping around
    all_cuts.sort(key=lambda x: x["top_cut"])

    # 'set' removes overlapping cuts
    top_cut_positions = sorted(list(set([c["top_cut"] for c in all_cuts])))

    seq_len = len(dna_seq)
    fragments = []

    if not top_cut_positions:
        # no cuts found
        fragments.append({
            "start": 0,
            "end": seq_len,
            "length": seq_len,
            "sequence": dna_seq
        })
    else:
        boundaries = [0] + top_cut_positions + [seq_len]
        for i in range(len(boundaries) - 1):
            start = boundaries[i]
            end = boundaries[i + 1]
            frag_seq = dna_seq[start:end]
            fragments.append({
                "start": start,
                "end": end,
                "length": len(frag_seq),
                "sequence": frag_seq
            })

    return {
        "enzymes_used": enzyme_names,
        "total_cleavages": len(all_cuts),
        "cut_details": all_cuts,
        "cut_positions_top": top_cut_positions,
        "fragments": fragments
    }


def print_digest_report(digest_result: dict, seq_length: int):
    enzymes_str = ", ".join(digest_result["enzymes_used"])
    print(f" RESTRICTION DIGEST REPORT: [{enzymes_str}]")
    print(f"Total DNA Length: {seq_length} bp")
    print(f"Total Number of Cleavages: {digest_result['total_cleavages']}\n")

    if digest_result["total_cleavages"] > 0:
        print("Cleavage Positions (5' -> 3' Top Strand Index):")
        print(f"  {'Enzyme':<10} {'Site Range':<15} {'Top Cut (5\')':<15} {'Bottom Cut (3\')':<15}")
        for cut in digest_result["cut_details"]:
            site_rng = f"{cut['site_start']}-{cut['site_start'] + len(cut['site_seq'])}"
            print(f"  {cut['enzyme']:<10} {site_rng:<15} {cut['top_cut']:<15} {cut['bot_cut']:<15}")
        print()

    print(f"Obtained DNA Fragments ({len(digest_result['fragments'])} total):")
    print(f"  {'Fragment #':<12} {'Span [Start, End)':<20} {'Length (bp)':<15}")
    for idx, frag in enumerate(digest_result["fragments"], 1):
        span_str = f"[{frag['start']}, {frag['end']})"
        print(f"  {idx:<12} {span_str:<20} {frag['length']:<15}")
    print("\n")


if __name__ == "__main__":
    # fetch sequence from NCBI
    dna_seq = fetch_ncbi_sequence("NC_001416.1")
    comp_seq = get_complement(dna_seq)

    print(f"Loaded DNA Sequence ({len(dna_seq)} bp)")
    print(f"5' ... {dna_seq[:50]} ... 3'")
    print(f"3' ... {comp_seq[:50]} ... 5'\n")

    # EcoRI
    print("EcoRI Digestion")
    ecori_result = digest_dna(dna_seq, ["EcoRI"])
    print_digest_report(ecori_result, len(dna_seq))

    # EcoRI + BamHI + HindIII
    print("EcoRI + BamHI + HindIII Digestion")
    multi_result = digest_dna(dna_seq, ["EcoRI", "BamHI", "HindIII"])
    print_digest_report(multi_result, len(dna_seq))

    # all 5
    print("All 5 digestion")
    all_5_result = digest_dna(dna_seq, list(RESTRICTION_ENZYMES.keys()))
    print_digest_report(all_5_result, len(dna_seq))