from Bio import Align
from Bio.Seq import Seq

print("=== Lesson 5: Pairwise Sequence Alignment ===")

# Two versions of the Waxy gene from different rice subspecies
# Japonica (sticky rice) vs Indica (fluffy rice)
japonica = Seq("ATGGCGATGCAAGATCAAGCTATGGCGATGCAAGATCAAGCT")
indica   = Seq("ATGGCGATGCAAGATCAAGCTATGGCAATGCAGGATCAAGCT")

# Create aligner
aligner = Align.PairwiseAligner()
aligner.mode = "global"   # Global = align full sequences end to end

# Run alignment
alignments = aligner.align(japonica, indica)
best = alignments[0]

print(f"Japonica : {japonica}")
print(f"Indica   : {indica}")
print(f"\nAlignment score : {best.score}")
print(f"\nBest alignment:")
print(best)

# Calculate identity percentage
matches = sum(a == b for a, b in zip(japonica, indica))
identity = (matches / len(japonica)) * 100
print(f"Sequence identity: {identity:.1f}%")
print(f"Mismatches       : {len(japonica) - matches}")