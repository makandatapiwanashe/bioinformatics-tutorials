from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
from Bio.Data import CodonTable

print("=== Lesson 12: Fusion Protein Design ===\n")

# ============================================================
# Our 3 enzyme CDS sequences (shortened for demo)
# In real work you would fetch these from NCBI using Lesson 3/4
# Enzyme 1: Alpha-amylase (starch degradation)
# Enzyme 2: Glucoamylase (glucose release)
# Enzyme 3: Pullulanase (debranching enzyme)
# ============================================================

enzyme1_cds = "ATGCAAGTCGCTTTTGCATTCCTGGCGATCGCTTTCATGGATCCATCGGCGCAAATCGCCCAGTTCGCATAA"
enzyme2_cds = "ATGGCGATGCAAGATCAAGCTATGGCGATCAAGCTATGGCGATGCAAGATCAAGCTATGCAAGCATAA"
enzyme3_cds = "ATGCCTGATCCATCGGCGCAAATCGCCCAGTTCGCAGCCATGGCGATGCAAGATCAAGCTATGCCATAA"

# ============================================================
# LINKER SEQUENCES
# Flexible linker: (GGGGS)x3 — allows each enzyme to move freely
# Rigid linker:    (EAAAK)x3 — keeps enzymes separated like a rod
# ============================================================
flexible_linker_aa = "GGGGSGGGGSGGGGSGGGGS"   # Amino acid sequence
rigid_linker_aa    = "EAAAKEAAAKEAAAK"         # Amino acid sequence

# Convert linker amino acids → DNA (using E. coli preferred codons)
# GGGGS: G=GGT, G=GGT, G=GGT, G=GGT, S=TCT
# EAAAK: E=GAA, A=GCT, A=GCT, A=GCT, K=AAA
flexible_linker_dna = "GGTGGTGGCGGTAGTGGTGGTGGCGGTAGTGGTGGTGGCGGTAGTGGTGGTGGCGGTAGC"
rigid_linker_dna    = "GAAGCTGCTGCTAAAGAAGCTGCTGCTAAAGAAGCTGCTGCTAAA"

print("=== Individual Components ===")

# Remove stop codons from each enzyme for fusion (all but last)
e1 = enzyme1_cds.replace("TAA", "")  # Remove stop codon
e2 = enzyme2_cds.replace("TAA", "")
e3 = enzyme3_cds  # Keep stop codon only on LAST enzyme

print(f"Enzyme 1 (no stop): {len(e1)} bp")
print(f"Enzyme 2 (no stop): {len(e2)} bp")
print(f"Enzyme 3 (with stop): {len(e3)} bp")
print(f"Flexible linker   : {len(flexible_linker_dna)} bp\n")

# ============================================================
# BUILD THE FUSION GENE: Enzyme1 — Linker — Enzyme2 — Linker — Enzyme3
# ============================================================
fusion_dna = Seq(e1 + flexible_linker_dna + e2 + flexible_linker_dna + e3)

print("=== Fusion Gene Assembly ===")
print(f"Total fusion DNA length: {len(fusion_dna)} bp")
print(f"First 80bp: {fusion_dna[:80]}")
print(f"Last  80bp: {fusion_dna[-80:]}\n")

# Translate to fusion protein
fusion_protein = fusion_dna.translate(to_stop=True)
print(f"=== Fusion Protein ===")
print(f"Total length  : {len(fusion_protein)} amino acids")
print(f"First 30 aa   : {fusion_protein[:30]}")
print(f"Middle 30 aa  : {fusion_protein[len(fusion_protein)//2-15:len(fusion_protein)//2+15]}")
print(f"Last 30 aa    : {fusion_protein[-30:]}\n")

# ============================================================
# Save fusion gene as FASTA
# ============================================================
fusion_record = SeqRecord(
    fusion_dna,
    id="FUSION_001",
    name="Enzyme1_Linker_Enzyme2_Linker_Enzyme3",
    description="Amylase-Glucoamylase-Pullulanase fusion protein | Flexible GGGGS linker | E.coli codon optimized"
)

with open("fusion_enzyme.fasta", "w") as f:
    SeqIO.write(fusion_record, f, "fasta")

print(f"✅ Fusion gene saved to: fusion_enzyme.fasta")
print(f"\n=== Architecture Summary ===")
print(f"[Enzyme1] — [GGGGS×4 linker] — [Enzyme2] — [GGGGS×4 linker] — [Enzyme3]")
print(f"  {len(e1)//3} aa       +  {len(flexible_linker_dna)//3} aa linker     +  {len(e2)//3} aa       +  {len(flexible_linker_dna)//3} aa linker     +  {len(e3)//3-1} aa")
print(f"  Total protein: {len(fusion_protein)} amino acids")