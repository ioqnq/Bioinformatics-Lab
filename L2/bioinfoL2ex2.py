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


found = False
j=0

while not found :
    result = [];
    substring=S[j:j + 3]
    
    while substring != 'ATG' :
        j+=1
        substring=S[j:j + 3]
    
    if j > len(S) - 3:
        print("No start codon found.")    
        
    for i in range (j, len(S)-2, 3):
        substring=S[i:i + 3]
        if substring in ("TAA", "TAG", "TGA"):
            found = True
            break
        result.append(genetic_code[substring])

separator = ','
print(separator.join(result))
     

    