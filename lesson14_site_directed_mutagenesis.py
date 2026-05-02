from Bio.Seq import Seq
from Bio import Entrez, SeqIO

Entrez.email = "tapiwanashe@example.com"

print("=== Lesson 14: Site-Directed Mutagenesis in Python ===\n")

# Fetch rice Waxy gene CDS
handle = Entrez.efetch(db="nucleotide", id="X53694", rettype="gb", retmode="text")
record = SeqIO.read(handle, "genbank")
handle.close()

cds_seq = None
for feature in record.features:
    if feature.type == "CDS":
        cds_seq = feature.extract(record.seq)
        break

wildtype_protein = cds_seq.translate(to_stop=True)

print(f"Wild-type CDS    : {len(cds_seq)} bp")
print(f"Wild-type protein: {len(wildtype_protein)} amino acids")
print(f"First 50 aa      : {wildtype_protein[:50]}\n")

# ============================================================
# FUNCTION: Introduce a point mutation at a specific AA position
# ============================================================
def introduce_mutation(cds, aa_position, new_codon):
    """
    Replace codon at amino acid position (1-indexed) with new_codon.
    Returns mutant DNA sequence.
    """
    dna = list(str(cds))
    codon_start = (aa_position - 1) * 3   # Convert AA position to DNA position
    dna[codon_start]     = new_codon[0]
    dna[codon_start + 1] = new_codon[1]
    dna[codon_start + 2] = new_codon[2]
    return Seq("".join(dna))

# ============================================================
# MUTATION 1: Serine (S) → Alanine (A) at position 12
# S12A mutation — classic active site probe
# Serine is often a catalytic residue; Ala removes its -OH group
# ============================================================
print("--- Mutation 1: S12A (Serine → Alanine at position 12) ---")
print("Biology: Serine residues in enzyme active sites carry -OH groups")
print("         that are critical for substrate binding and catalysis.")
print("         Replacing S with A (no -OH) tests if position 12 is essential.\n")

mutant1_dna = introduce_mutation(cds_seq, aa_position=12, new_codon="GCT")
mutant1_protein = mutant1_dna.translate(to_stop=True)

# Find differences
changes = [(i+1, wt, mt) for i, (wt, mt) in
           enumerate(zip(str(wildtype_protein), str(mutant1_protein))) if wt != mt]

print(f"Wild-type at pos 12 : {wildtype_protein[11]}")
print(f"Mutant    at pos 12 : {mutant1_protein[11]}")
print(f"Changes detected    : {changes}")
print(f"Protein length same : {len(wildtype_protein) == len(mutant1_protein)}\n")

# ============================================================
# MUTATION 2: Glycine (G) → Aspartate (D) at position 8
# G8D mutation — introduces a large charged residue
# G is tiny and flexible; D is large and negatively charged
# Often used to DISRUPT enzyme function deliberately (control experiment)
# ============================================================
print("--- Mutation 2: G8D (Glycine → Aspartate at position 8) ---")
print("Biology: Glycine is the smallest amino acid — adds flexibility.")
print("         Aspartate is large and negatively charged.")
print("         G8D tests whether flexibility at position 8 is required.\n")

mutant2_dna = introduce_mutation(cds_seq, aa_position=8, new_codon="GAT")
mutant2_protein = mutant2_dna.translate(to_stop=True)

changes2 = [(i+1, wt, mt) for i, (wt, mt) in
            enumerate(zip(str(wildtype_protein), str(mutant2_protein))) if wt != mt]
print(f"Wild-type at pos 8 : {wildtype_protein[7]}")
print(f"Mutant    at pos 8 : {mutant2_protein[7]}")
print(f"Changes detected   : {changes2}\n")

# ============================================================
# MUTATION 3: DOUBLE MUTANT (S12A + G8D simultaneously)
# Real research often tests combinations
# ============================================================
print("--- Mutation 3: Double Mutant S12A + G8D ---")
mutant3_dna = introduce_mutation(cds_seq, aa_position=12, new_codon="GCT")
mutant3_dna = introduce_mutation(mutant3_dna, aa_position=8, new_codon="GAT")
mutant3_protein = mutant3_dna.translate(to_stop=True)

all_changes = [(i+1, wt, mt) for i, (wt, mt) in
               enumerate(zip(str(wildtype_protein), str(mutant3_protein))) if wt != mt]
print(f"Total mutations introduced : {len(all_changes)}")
print(f"Changed positions          : {all_changes}\n")

# ============================================================
# Save all variants as FASTA for AlphaFold comparison
# ============================================================
with open("mutant_variants.fasta", "w") as f:
    f.write(f">Waxy_WT | Wild-type rice GBSSI\n{wildtype_protein}\n\n")
    f.write(f">Waxy_S12A | Single mutant Serine12->Alanine\n{mutant1_protein}\n\n")
    f.write(f">Waxy_G8D | Single mutant Glycine8->Aspartate\n{mutant2_protein}\n\n")
    f.write(f">Waxy_S12A_G8D | Double mutant\n{mutant3_protein}\n\n")

print(f"✅ All 4 variants saved to: mutant_variants.fasta")
print(f"   Submit to AlphaFold to compare 3D structural changes!")
print(f"\n=== Mutagenesis Summary ===")
print(f"{'Variant':<20} {'Length':<10} {'Mutations'}")
print("-" * 50)
print(f"{'Wild-type':<20} {len(wildtype_protein):<10} None")
print(f"{'S12A':<20} {len(mutant1_protein):<10} S→A at position 12")
print(f"{'G8D':<20} {len(mutant2_protein):<10} G→D at position 8")
print(f"{'S12A + G8D':<20} {len(mutant3_protein):<10} Both above")