'''
Gel electrophoresis is an analysis method used in all disciplines of the life sciences. The results of gel electrophoresis indicate the relative sizes of the fragments, which is useful for restriction mapping and for analyzing PCR fragments.
1. Take an arbitrary DNA sequence from NCBI (National Center for Biotechnology Information), between 1000 and 3000 nucleotides (letters).
2. Take 10 random samples from this sequence, between 100 and 3000 bases.
3. Store these samples in an array.
4. Simulate the migration of these DNA segments on the electrophoresis gel, based on their molecular weight (number of nucleotides).
Note: Short DNA fragments meet small friction forces and travel fast through the electrophoresis gel, while long DNA fragments exhibit a high friction force and travel slowly through the gel.
'''


import math
import random
import matplotlib.pyplot as plt

bases = ['A', 'T', 'C', 'G']
dna_sequence = ''.join(random.choices(bases, k=2500))
seq_length = len(dna_sequence)

samples = []
for _ in range(10):
    sample_len = random.randint(100, seq_length)
    start_pos = random.randint(0, seq_length - sample_len)
    samples.append(dna_sequence[start_pos : start_pos + sample_len])

def calculate_migration(fragment_length, gel_length=10.0):
    min_log = math.log10(100) # log scaling for speed
    max_log = math.log10(3000)
    normalized = (max_log - math.log10(fragment_length)) / (max_log - min_log)
    return normalized * gel_length

fig, ax = plt.subplots(figsize=(10, 6))
ax.set_facecolor('#1e2229')

for i, frag in enumerate(samples, 1):
    y_pos = calculate_migration(len(frag))
    ax.hlines(y=y_pos, xmin=i - 0.35, xmax=i + 0.35, color='#38ef7d', linewidth=4)
    ax.text(i, y_pos - 0.25, f"{len(frag)}", color='#a0aab2', ha='center', fontsize=8)

ax.set_ylim(10.5, -0.5)
ax.set_xlim(0, 11)
ax.set_xticks(range(1, 11))
ax.set_xticklabels([f'S{i}' for i in range(1, 11)])
ax.set_ylabel("Migration distance")
ax.set_title("Simulated gel alectrophoresis")
plt.tight_layout()
plt.show()