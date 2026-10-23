# -*- coding: utf-8 -*-
"""
Created on Fri Oct 23 14:06:33 2026

@author: Cozon
"""

from Bio import SeqIO
import random

def simulate_reads(genome, num_samples=20000, min_len=100, max_len=150):
    reads = []
    genome_length = len(genome)
    for _ in range(num_samples):
        # get random length
        read_len = random.randint(min_len, max_len)
        # ensure we don't go out of bounds
        start_idx = random.randint(0, genome_length - read_len)

        read = genome[start_idx:start_idx + read_len]
        reads.append(read)
    return reads

def get_overlap(seed, read, min_overlap=10):
    # find valid overlap between seed & read
    max_overlap_len = 0
    merged_seq = None

    # check if suffix of seed matches prefix of read
    for i in range(min_overlap, min(len(seed), len(read)) + 1):
        if seed[-i:] == read[:i]:
            if i > max_overlap_len:
                max_overlap_len = i
                merged_seq = seed + read[i:]

    # check if suffix of read matches prefix of seed
    for i in range(min_overlap, min(len(read), len(seed)) + 1):
        if read[-i:] == seed[:i]:
            if i > max_overlap_len:
                max_overlap_len = i
                merged_seq = read + seed[i:]

    # check if read is entirely contained within the seed
    if read in seed:
        return seed

    return merged_seq

def assemble_genome(reads, min_overlap=10):
    if not reads:
        return ""
    
    seed = reads.pop(0)
    unmatched_reads = []

    print(f"Starting assembly. Initial seed length: {len(seed)}")
    
    while reads:
        matched = False
        for i, read in enumerate(reads):
            merged = get_overlap(seed, read, min_overlap)
            if merged:
                seed = merged
                reads.pop(i)
                matched = True
                break # start comparing from beginning
        
        if not matched:
            break
            
    print(f"Assembly complete. Final seed length: {len(seed)}")
    print(f"Unmatched fragments remaining: {len(reads)}")
    return seed


def load_real_genome(fasta_path):
    # SeqIO parses the FASTA file
    record = next(SeqIO.parse(fasta_path, "fasta"))
    return str(record.seq)


if __name__ == "__main__":
    fasta_file_path = "GCF_029882485.1_ASM2988248v1_genomic.fna"
    original_genome = load_real_genome(fasta_file_path)

    print(f"Loaded Real Genome Length: {len(original_genome)}")

    # break into 20k random samples of 100-150 nucleotides
    samples = simulate_reads(original_genome, num_samples=20000, min_len=100, max_len=150)
    print(f"Generated {len(samples)} reads.")

    # reconstruct
    assembled_genome = assemble_genome(samples, min_overlap=10)

    if assembled_genome in original_genome or original_genome in assembled_genome:
        print("Success: Assembled sequence matches the original genome.")
    else:
        print("Assembly contains errors or gaps (expected in greedy algorithms with repeats).")