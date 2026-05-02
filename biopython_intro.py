from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction

# Create a DNA sequence
dna = Seq("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")

print("=== Lesson 1: DNA Sequence Basics ===")
print(f"DNA sequence :  {dna}")
print(f"Length        : {len(dna)} bases")

# Complement and Reverse Complement
print(f"Complement    : {dna.complement()}")
print(f"Rev complement: {dna.reverse_complement()}")

# Transcription: DNA → mRNA
rna = dna.transcribe()
print(f"\nRNA (mRNA)    : {rna}")

# Translation: DNA → Protein
protein = dna.translate()
print(f"Protein       : {protein}")

# GC content — important quality metric in genetics
gc = gc_fraction(dna) * 100
print(f"\nGC content    : {gc:.1f}%")
print(f"AT content    : {100 - gc:.1f}%")