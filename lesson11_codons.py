from Bio import Entrez, SeqIO
from Bio.Data import CodonTable
from collections import Counter

Entrez.email = "tapiwanashe@example.com"

print("=== Lesson 11: Codon Usage Analysis ===\n")

# Fetch the rice Waxy gene CDS
handle = Entrez.efetch(db="nucleotide", id="X53694", rettype="gb", retmode="text")
record = SeqIO.read(handle, "genbank")
handle.close()

# Extract the CDS sequence
cds_seq = None
for feature in record.features:
    if feature.type == "CDS":
        cds_seq = feature.extract(record.seq)
        break

print(f"CDS length: {len(cds_seq)} bp ({len(cds_seq)//3} codons)\n")

# --- Count every codon ---
codons = [str(cds_seq[i:i+3]) for i in range(0, len(cds_seq)-2, 3)]
codon_counts = Counter(codons)
total_codons = len(codons)

# --- Top 15 most used codons ---
standard_table = CodonTable.standard_dna_table
print("--- Top 15 Most Used Codons ---")
print(f"{'Codon':<8} {'Count':<8} {'Freq %':<10} {'Amino Acid'}")
print("-" * 40)
for codon, count in codon_counts.most_common(15):
    freq = (count / total_codons) * 100
    aa = standard_table.forward_table.get(codon, "Stop")
    print(f"{codon:<8} {count:<8} {freq:<10.2f} {aa}")

# --- GC content per codon position ---
from Bio.SeqUtils import GC123
gc_total, gc1, gc2, gc3 = GC123(cds_seq)
print(f"Total GC%      : {gc_total:.1f}%")
print(f"Position 1 GC%: {gc1:.1f}%")
print(f"Position 2 GC%: {gc2:.1f}%")
print(f"Position 3 GC%: {gc3:.1f}% ← Wobble position (most variable)")
print(f"\n--- Codon Position GC Content ---")
print(f"Position 1 GC%: {gc1:.1f}%")
print(f"Position 2 GC%: {gc2:.1f}%")
print(f"Position 3 GC%: {gc3:.1f}% ← Wobble position (most variable)")
# --- Rare codons check for E. coli ---
ecoli_rare = ["ATA", "AGA", "AGG", "CTA", "CGA", "CGG"]
print("\n--- Rare Codon Check for E. coli Expression ---")
for codon in ecoli_rare:
    count = codon_counts.get(codon, 0)
    freq = (count / total_codons) * 100
    flag = "⚠️  RARE — may slow production" if count > 3 else "✅ OK"
    print(f"  {codon}: {count:>3} occurrences ({freq:.1f}%) {flag}")

print(f"\n✅ Codon analysis complete — {len(codon_counts)} unique codons found")