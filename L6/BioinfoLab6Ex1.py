'''
Make an artificial sequence of 200 to 400 in which to simulate 5-4 transposable elements.
Implement a software app to detect the positions of the trans elements (star, end) within
the created DNA seq
'''

import random

BASES = ["A", "T", "C", "G"]


def random_dna(length: int) -> str:
    return "".join(random.choices(BASES, k=length))


def generate_te_sequence(
    host_len: int = 240, num_tes: int = 5, seed: int = 101
) -> tuple[str, list[str], list[dict]]:
    random.seed(seed)

    seq = random_dna(host_len)

    # 4-5 distinct transposable element sequences
    te_library = [random_dna(random.randint(15, 25)) for _ in range(num_tes)]

    # pick non-overlapping insertion sites
    margin = 10
    step = (host_len - 2 * margin) // num_tes
    insertion_sites = [
        random.randint(margin + i * step, margin + (i + 1) * step - 1)
        for i in range(num_tes)
    ]

    # insert from right to left to earlier indices dont get dislodged
    for idx in range(num_tes - 1, -1, -1):
        pos = insertion_sites[idx]
        te_seq = te_library[idx]
        seq = seq[:pos] + te_seq + seq[pos:]

    # caclulate final [start, end) positions after all insertions
    ground_truth = []
    cumulative_shift = 0
    for idx in range(num_tes):
        te_seq = te_library[idx]
        start = insertion_sites[idx] + cumulative_shift
        end = start + len(te_seq)
        ground_truth.append({
            "id": f"TE_{idx + 1}",
            "start": start,
            "end": end,
            "sequence": te_seq,
        })
        cumulative_shift += len(te_seq)

    return seq, te_library, ground_truth


def detect_transposable_elements(
    dna_seq: str, te_library: list[str]
) -> list[dict]:
    detections = []

    for idx, te_seq in enumerate(te_library, 1):
        pos = dna_seq.find(te_seq)
        while pos != -1:
            detections.append({
                "id": f"TE_{idx}",
                "start": pos,
                "end": pos + len(te_seq),
                "sequence": te_seq,
            })
            pos = dna_seq.find(te_seq, pos + 1)

    detections.sort(key=lambda x: x["start"])
    return detections


if __name__ == "__main__":
    dna_sequence, te_library, truth = generate_te_sequence(
        host_len=240, num_tes=5, seed=101
    )

    print(f"Generated DNA Sequence (Length: {len(dna_sequence)}):")
    for idx in range(0, len(dna_sequence), 60):
        print(f"  {idx:03d}: {dna_sequence[idx:idx+60]}")

    print("\nInserted TEs [start, end):")
    for te in truth:
        print(f"  {te['id']}: start={te['start']}, end={te['end']}")

    detected = detect_transposable_elements(dna_sequence, te_library)

    print("\nDetected TEs [start, end):")
    for hit in detected:
        print(f"  {hit['id']}: start={hit['start']}, end={hit['end']}")