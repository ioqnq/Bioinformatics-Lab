# -*- coding: utf-8 -*-
"""
Created on Fri Oct  9 13:37:28 2026

@author: Cozon
"""
import matplotlib.pyplot as plt


S = '''AGCAAAAGCAGGAGTTCAAAATGAATCCAAATCAGAAAATAATAACCATTGGGTCAATCTGTATGGGGAT
CGGAATAATCAGCCTAATATTACAAATTGGAAACATAATCTCAATGTGGGTTAGTCATTCAATTCAGACT
GAAAATCAAAATCACCATGAAGCATGCAACCCAAGCATTGCTGGACAGGATGCAGCTTCAGTGGCACTAG
CAGGCAATTCCTCTCTTTGTCCCATTAGTGGGTGGGCTATATACAGTAAAGACAATGGTATAAGAATTGG
CTCCAAAGGAGACGTATTTGTCATAAGAGAGCCATTTATTTCATGCTCTCACTTGGAATGCAGGACCTTT
TTTCTGACTCAGGGCGCCTTGTTGAATGACAAACACTCAAATGGAACCGTTAAAGACAGAAGCCCTTATA
GAACCTTGATGAGCTGTCCTGTTGGTGAAGCTCCTTCTCCCTACAATTCAAGGTTCGTGTCGGTTGCATG
GTCAGCAAGTGCCTGCCATGATGGCATGGGTTGGCTAACAATCGGAATTTCTGGTCCAGATAATGGAGCA
GTGGCTGTATTAAAATACAATGGTATAATAACAGACACCATCAAAAGTTGGAAAAATAACATATTGAGAA
CGCAAGAGTCTGAATGTGCCTGTATAAATGGTTCATGTTTCACTATAATGACCGATGGCCCAAGTAATGG
GCAGGCCTCGTACAAAATTTTCAAGATAGAAAAGGGGAAGGTAGTCAAATCAAGTGAATTAAATGCACCT
AATTACCACTACGAGGAATGTTCTTGTTATCCTGATGCAGGTGAAGTAATGTGTGTATGCAGGGATAATT
GGCATGGTTCGAATCGACCATGGGTGTCTTTCAATAAAAACCTTGATTATCAAATAGGTTACATCTGCAG
TGGGGTTTTTGGTGATAATCCACGACCCAATGATGGAACAGGCAGCTGTGGTCCAGTGTCTTCTAATGGA
GCATATGGGATAAAGGGGTTCTCATTTAAGTATGGTAATGGTGTTTGGATAGGGAGAACCAAAAGCACTA
GTTCCAGAAGCGGGTTTGAGATGATTTGGGATCCCAATGGATGGACAGAAACTGACAGCAGTTTCTCTGT
GAAGCAAGATATTGTAGCAATAACTGATTGGTCGGGATATAGCGGGAGTTTCGTCCAACACCCTGAATTA
ACAGGGTTGGACTGCATGAGGCCTTGTTTCTGGGTTGAACTGATCAGGGGACGGCCCAACCACAATACGA
TCTGGACTAGTGGGAGCAGCATTTCCTTCTGTGGTGTGAACAGCGATACTGTAGGTTGGTCTTGGCCAGA
CGGTGCTGAGTTGCCATTCACCATTGACAAGTAGTTTGTTCAAAAAAACTCCTTGTTTCTACT'''
S = ''.join(S.split()).upper()

genetic_code = {
    # Phenylalanine
    "TTT": "Phenylalanine",
    "TTC": "Phenylalanine",

    # Leucine
    "TTA": "Leucine",
    "TTG": "Leucine",
    "CTT": "Leucine",
    "CTC": "Leucine",
    "CTA": "Leucine",
    "CTG": "Leucine",

    # Isoleucine
    "ATT": "Isoleucine",
    "ATC": "Isoleucine",
    "ATA": "Isoleucine",

    # Methionine (Start codon)
    "ATG": "Methionine",

    # Valine
    "GTT": "Valine",
    "GTC": "Valine",
    "GTA": "Valine",
    "GTG": "Valine",

    # Serine
    "TCT": "Serine",
    "TCC": "Serine",
    "TCA": "Serine",
    "TCG": "Serine",
    "AGT": "Serine",
    "AGC": "Serine",

    # Proline
    "CCT": "Proline",
    "CCC": "Proline",
    "CCA": "Proline",
    "CCG": "Proline",

    # Threonine
    "ACT": "Threonine",
    "ACC": "Threonine",
    "ACA": "Threonine",
    "ACG": "Threonine",

    # Alanine
    "GCT": "Alanine",
    "GCC": "Alanine",
    "GCA": "Alanine",
    "GCG": "Alanine",

    # Tyrosine
    "TAT": "Tyrosine",
    "TAC": "Tyrosine",

    # Histidine
    "CAT": "Histidine",
    "CAC": "Histidine",

    # Glutamine
    "CAA": "Glutamine",
    "CAG": "Glutamine",

    # Asparagine
    "AAT": "Asparagine",
    "AAC": "Asparagine",

    # Lysine
    "AAA": "Lysine",
    "AAG": "Lysine",

    # Aspartic acid
    "GAT": "Aspartic acid",
    "GAC": "Aspartic acid",

    # Glutamic acid
    "GAA": "Glutamic acid",
    "GAG": "Glutamic acid",

    # Cysteine
    "TGT": "Cysteine",
    "TGC": "Cysteine",

    # Tryptophan
    "TGG": "Tryptophan",

    # Arginine
    "CGT": "Arginine",
    "CGC": "Arginine",
    "CGA": "Arginine",
    "CGG": "Arginine",
    "AGA": "Arginine",
    "AGG": "Arginine",

    # Glycine
    "GGT": "Glycine",
    "GGC": "Glycine",
    "GGA": "Glycine",
    "GGG": "Glycine",

    # Stop codons
    "TAA": "Stop",
    "TAG": "Stop",
    "TGA": "Stop",
}

counts = []
j = 0

for frame in range(3):
  count = 0
  
  for j in range(frame, len(S) - 2, 3):
    if S[j:j+3] == "ATG":
      for i in range (j+3, len(S) - 2, 3):
        substring = S[i:i+3]

        if substring in ("TAA", "TAG", "TGA"):
          count+= 1
          break

  counts.append(count)       

for frame, count in enumerate(counts, start=1):
    print(f"Frame {frame}: {count}")

plt.bar(["Frame 1", "Frame 2", "Frame 3"], counts)
plt.xlabel("Reading frame")
plt.ylabel("Number of complete ORFs")
plt.title("Complete ORFs per reading frame")
plt.show()
     

    