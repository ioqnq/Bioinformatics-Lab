import itertools
import os
from collections import Counter
from Bio import SeqIO
import google.generativeai as genai
from dotenv import load_dotenv

load_dotenv()

API_KEY = os.getenv("GEMINI_API_KEY")

RNA_CODON_TABLE = {
    'AUA': 'Isoleucine', 'AUC': 'Isoleucine', 'AUU': 'Isoleucine', 'AUG': 'Methionine',
    'ACA': 'Threonine', 'ACC': 'Threonine', 'ACG': 'Threonine', 'ACU': 'Threonine',
    'AAC': 'Asparagine', 'AAU': 'Asparagine', 'AAA': 'Lysine', 'AAG': 'Lysine',
    'AGC': 'Serine', 'AGU': 'Serine', 'AGA': 'Arginine', 'AGG': 'Arginine',
    'CUA': 'Leucine', 'CUC': 'Leucine', 'CUG': 'Leucine', 'CUU': 'Leucine',
    'CCA': 'Proline', 'CCC': 'Proline', 'CCG': 'Proline', 'CCU': 'Proline',
    'CAC': 'Histidine', 'CAU': 'Histidine', 'CAA': 'Glutamine', 'CAG': 'Glutamine',
    'CGA': 'Arginine', 'CGC': 'Arginine', 'CGG': 'Arginine', 'CGU': 'Arginine',
    'GUA': 'Valine', 'GUC': 'Valine', 'GUG': 'Valine', 'GUU': 'Valine',
    'GCA': 'Alanine', 'GCC': 'Alanine', 'GCG': 'Alanine', 'GCU': 'Alanine',
    'GAC': 'Aspartic Acid', 'GAU': 'Aspartic Acid', 'GAA': 'Glutamic Acid', 'GAG': 'Glutamic Acid',
    'GGA': 'Glycine', 'GGC': 'Glycine', 'GGG': 'Glycine', 'GGU': 'Glycine',
    'UCA': 'Serine', 'UCC': 'Serine', 'UCG': 'Serine', 'UCU': 'Serine',
    'UUC': 'Phenylalanine', 'UUU': 'Phenylalanine', 'UUA': 'Leucine', 'UUG': 'Leucine',
    'UAC': 'Tyrosine', 'UAU': 'Tyrosine', 'UAA': 'Stop', 'UAG': 'Stop',
    'UGC': 'Cysteine', 'UGU': 'Cysteine', 'UGA': 'Stop', 'UGG': 'Tryptophan',
}


def analyze_viral_genome(fasta_path, api_key):
    # read genome and covert T to U
    record = next(SeqIO.parse(fasta_path, "fasta"))
    genome = str(record.seq).upper().replace('T', 'U')

    # generate all possible RNA codons
    bases = ['A', 'C', 'G', 'U']
    all_64_codons = [''.join(p) for p in itertools.product(bases, repeat=3)]
    codon_counts = {codon: 0 for codon in all_64_codons}

    # -2 to remain within bounds
    for i in range(len(genome) - 2):
        window = genome[i : i + 3]
        if window in codon_counts:
            codon_counts[window] += 1

    print("Codon Frequencies:")
    for codon in codon_counts.keys():
        print(f"{codon}: {codon_counts[codon]:,}")

    top_10 = Counter(codon_counts).most_common(10)
    print("\nTop 10 most frequent codons:")
    top_amino_acids = set() # ensure no aminoacid dupes
    for rank, (codon, count) in enumerate(top_10, 1):
        amino_acid = RNA_CODON_TABLE.get(codon, "Unknown") # default to Unkown
        if amino_acid != "Stop":
            top_amino_acids.add(amino_acid)
        print(f"#{rank}: {codon} - {count} times ({amino_acid})")

    print("\nQuerying API to identify foods that lack specific amino acids associated with the virus's building blocks...")
    genai.configure(api_key=api_key)
    model = genai.GenerativeModel('gemini-3.5-flash')

    prompt = f"""
    The most highly prominent aminoacids in the virus's building blocks: {', '.join(top_amino_acids)}. 

    Provide a bulleted list of specific foods 
    that lack (or are extremely low in) these specific amino acids.
    """

    response = model.generate_content(prompt)
    print("\nAPI Analysis:")
    print(response.text)

if __name__ == "__main__":
    fasta_file_path = "GCF_029882485.1_ASM2988248v1_genomic.fna"

    analyze_viral_genome(fasta_file_path, API_KEY)