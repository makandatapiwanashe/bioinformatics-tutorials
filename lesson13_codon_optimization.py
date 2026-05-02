from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from collections import Counter

Entrez.email = "tapiwanashe@example.com"

print("=== Lesson 13: Codon Optimization for E. coli ===\n")

# --- E. coli preferred codons (most abundant tRNA match) ---
# For each amino acid, this is the BEST codon to use in E. coli
ecoli_preferred = {
    'A': 'GCT', 'R': 'CGT', 'N': 'AAC', 'D': 'GAT', 'C': 'TGC',
    'Q': 'CAG', 'E': 'GAA', 'G': 'GGT', 'H': 'CAT', 'I': 'ATT',
    'L': 'CTG', 'K': 'AAA', 'M': 'ATG', 'F': 'TTT', 'P': 'CCG',
    'S': 'AGC', 'T': 'ACC', 'W': 'TGG', 'Y': 'TAT', 'V': 'GTT',
    '*': 'TAA'
}

# Rare codons in E. coli that cause ribosome stalling
ecoli_rare = {
    'ATA': 'ATT',  # Ile → preferred Ile
    'AGA': 'CGT',  # Arg → preferred Arg
    'AGG': 'CGT',  # Arg → preferred Arg (AGG was your biggest problem!)
    'CTA': 'CTG',  # Leu → preferred Leu
    'CGA': 'CGT',  # Arg → preferred Arg
    'CGG': 'CGT',  # Arg → preferred Arg
}

# Fetch rice Waxy CDS
print("Fetching rice Waxy gene from NCBI...")
handle = Entrez.efetch(db="nucleotide", id="X53694", rettype="gb", retmode="text")
record = SeqIO.read(handle, "genbank")
handle.close()

cds_seq = None
for feature in record.features:
    if feature.type == "CDS":
        cds_seq = feature.extract(record.seq)
        break

print(f"Original CDS: {len(cds_seq)} bp\n")

# --- Count rare codons BEFORE optimization ---
codons_original = [str(cds_seq[i:i+3]) for i in range(0, len(cds_seq)-2, 3)]
rare_before = {c: codons_original.count(c) for c in ecoli_rare if codons_original.count(c) > 0}

print("--- Rare Codons BEFORE Optimization ---")
for codon, count in rare_before.items():
    aa = CodonTable.standard_dna_table.forward_table.get(codon, "Stop")
    replacement = ecoli_rare[codon]
    print(f"  {codon} ({aa}): {count} occurrences → will replace with {replacement}")

# --- Perform codon optimization ---
optimized_codons = []
replacements_made = 0

for codon in codons_original:
    if codon in ecoli_rare:
        optimized_codons.append(ecoli_rare[codon])
        replacements_made += 1
    else:
        optimized_codons.append(codon)

optimized_seq = Seq("".join(optimized_codons))

# --- Count rare codons AFTER optimization ---
rare_after = {c: optimized_codons.count(c) for c in ecoli_rare}

print(f"\n--- Optimization Results ---")
print(f"Total replacements made : {replacements_made}")
print(f"Original length         : {len(cds_seq)} bp")
print(f"Optimized length        : {len(optimized_seq)} bp (same — only codons swapped)\n")

print("--- Rare Codons AFTER Optimization ---")
for codon in ecoli_rare:
    count = rare_after[codon]
    status = "✅ ELIMINATED" if count == 0 else f"⚠️ {count} remaining"
    print(f"  {codon}: {count} occurrences {status}")

# --- Verify protein sequence is IDENTICAL ---
standard_table = CodonTable.standard_dna_table
protein_original  = cds_seq.translate(to_stop=True)
protein_optimized = optimized_seq.translate(to_stop=True)

print(f"\n--- Protein Integrity Check ---")
print(f"Original protein  : {protein_original[:40]}...")
print(f"Optimized protein : {protein_optimized[:40]}...")
print(f"Proteins identical? {protein_original == protein_optimized}")
print(f"Protein length    : {len(protein_original)} aa (must not change!)")

# --- Save optimized sequence ---
with open("waxy_ecoli_optimized.fasta", "w") as f:
    f.write(f">Waxy_Ecoli_Optimized | Rice GBSSI | Codon optimized for E. coli\n")
    f.write(str(optimized_seq) + "\n")

print(f"\n✅ Optimized gene saved to: waxy_ecoli_optimized.fasta")
print(f"   Ready for E. coli expression!")