'''
Take an arbitrary DNA sequence from NCBI, between 1000 and 3000 nucleotides.
Implement a software application that detects repetitions between 6 and 10 bases
in the DNA sequence. The length of the repeated unit is between 3 and 5 bases.
'''

import random

dna_sequence = ''.join(random.choices(['A', 'T', 'C', 'G'], k=2000))

def find_repetitions(seq, min_unit=3, max_unit=5, min_total=6, max_total=10):
    n = len(seq)
    detected = []

    for i in range(n):
        for total_len in range(max_total, min_total - 1, -1):
            if i + total_len > n:
                continue

            window = seq[i : i + total_len]

            for unit_len in range(min_unit, max_unit + 1):
                unit = window[:unit_len]
                repeats_needed = (total_len // unit_len) + 1
                expected = (unit * repeats_needed)[:total_len]

                if window == expected:
                    # exclude single-letter reeats
                    if len(set(unit)) == 1:
                        continue

                    # exclude starting in the middle of a repeat
                    if i >= unit_len and seq[i - unit_len : i] == unit:
                        continue

                    # exclude cutting off a repeat that continues further
                    if i + total_len < n and seq[i + total_len] == unit[total_len % unit_len]:
                        continue

                    detected.append((i, unit, window))
                    break

    return detected


repeats = find_repetitions(dna_sequence)

for pos, unit, seq in repeats:
    print(f"Index {pos}: {seq} (unit: {unit})")
