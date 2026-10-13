# -*- coding: utf-8 -*-
"""
Created on Fri Oct  9 13:37:28 2026

@author: Cozon
"""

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

count = 0
j = 0

while j <= len(S) - 3:
    if S[j:j + 3] == "ATG":

        for i in range(j + 3, len(S) - 2, 3):
            substring = S[i:i + 3]

            if substring in ("TAA", "TAG", "TGA"):
                count += 1
                break

    j += 1

if count == 0:
    print("No complete sequences found.")
else:
    print(f"Number of possible sequences: {count}")
     

    