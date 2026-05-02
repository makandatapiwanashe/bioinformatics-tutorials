from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

print("=== Lesson 9: Protein Mutation Analysis ===\n")

# Original rice Waxy gene CDS (coding sequence - no introns)
wildtype_dna = Seq("ATGGATCCATCGGCGCAAATCGCCCAGTTCGCAGCCATGGCGATGCAAGATCAAGCTATGCCATAG")

print(f"=== Wild-Type Sequence ===")
print(f"DNA     : {wildtype_dna}")
protein_wt = wildtype_dna.translate(to_stop=True)
print(f"Protein : {protein_wt}")
print(f"Length  : {len(protein_wt)} amino acids\n")

# ============================================================
# MUTATION 1: Silent mutation (no effect on protein)
# Change codon at position 3: GCG → GCC (both = Alanine)
# ============================================================
silent_mutant = Seq(str(wildtype_dna).replace("ATGGATCCATCGGCG", "ATGGATCCATCGGCC"))
protein_silent = silent_mutant.translate(to_stop=True)

print(f"=== Mutation 1: Silent Mutation (position 15) ===")
print(f"DNA     : {silent_mutant}")
print(f"Protein : {protein_silent}")
print(f"Same as wildtype? {protein_wt == protein_silent} ← Silent = no change!\n")

# ============================================================
# MUTATION 2: Missense mutation (changes one amino acid)
# Change CAA (Glutamine/Q) → AAA (Lysine/K) at position 22
# ============================================================
missense_mutant = Seq(str(wildtype_dna).replace("GCGCAAATC", "GCGAAAATC"))
protein_missense = missense_mutant.translate(to_stop=True)

print(f"=== Mutation 2: Missense Mutation ===")
print(f"DNA     : {missense_mutant}")
print(f"Protein : {protein_missense}")

# Find which position changed
for i, (wt, mut) in enumerate(zip(str(protein_wt), str(protein_missense))):
    if wt != mut:
        print(f"Change  : Position {i+1} → {wt} (wildtype) changed to {mut} (mutant)")
print()

# ============================================================
# MUTATION 3: Nonsense mutation (creates premature stop codon)
# Change CCA (Proline/P) → TGA (Stop codon) — DESTROYS protein
# ============================================================
nonsense_mutant = Seq(str(wildtype_dna).replace("CCATCG", "TGATCG"))
protein_nonsense = nonsense_mutant.translate(to_stop=True)

print(f"=== Mutation 3: Nonsense Mutation (premature stop codon) ===")
print(f"DNA     : {nonsense_mutant}")
print(f"Protein : {protein_nonsense}")
print(f"Wildtype length : {len(protein_wt)} aa")
print(f"Mutant length   : {len(protein_nonsense)} aa ← Truncated protein!")

# ============================================================
# Summary
# ============================================================
print(f"\n=== Mutation Summary ===")
print(f"{'Mutation Type':<20} {'Protein Changed?':<20} {'Length'}")
print(f"{'-'*55}")
print(f"{'Wild-type':<20} {'(reference)':<20} {len(protein_wt)} aa")
print(f"{'Silent':<20} {'No':<20} {len(protein_silent)} aa")
print(f"{'Missense':<20} {'Yes (1 aa change)':<20} {len(protein_missense)} aa")
print(f"{'Nonsense':<20} {'Yes (truncated!)':<20} {len(protein_nonsense)} aa")