from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio import AlignIO

print("=== Lesson 8: Multiple Sequence Alignment ===\n")

# Waxy gene fragment from 5 different Oryza species
# Based on real sequences from your BLAST results in Lesson 7
sequences = [
    SeqRecord(Seq("CTTCTCTGCTTGTGTTGTTCTGTTGTTCATCAGGAAGAACATCTGCAAG"),
              id="O_sativa_Japonica", description="Oryza sativa Japonica"),

    SeqRecord(Seq("CTTCTCTGCTTGTGTTGTTCTGTTGTTCATCAGGAAGAACATCTGCAAG"),
              id="O_nivara",         description="Oryza nivara (wild)"),

    SeqRecord(Seq("CTTCTCTGCTTGTGTTGTTCTGTTGTTCATCAGGAAGAACATCTGCAAG"),
              id="O_barthii",        description="Oryza barthii (wild)"),

    SeqRecord(Seq("CTTCTCTGCTTGCGTTGTTCTGTTGTTCATCAGGAAGAACATCTACAAG"),
              id="O_sativa_Indica",  description="Oryza sativa Indica"),

    SeqRecord(Seq("CTTCTCTGCTTGTGTTGTTCTGTTGTTCATCAGGAAGAGCATCTGCAAG"),
              id="O_glumipatula",    description="Oryza glumipatula (wild)"),
]

# Build the Multiple Sequence Alignment object
msa = MultipleSeqAlignment(sequences)

print(f"Number of sequences : {len(msa)}")
print(f"Alignment length    : {msa.get_alignment_length()} bp\n")

print("--- Aligned Sequences ---")
print(msa)

# --- Find conserved positions ---
print("\n--- Conservation Analysis ---")
alignment_length = msa.get_alignment_length()
conserved = 0
variable  = 0
variable_positions = []

for i in range(alignment_length):
    column = msa[:, i]  # Get all bases at position i
    unique_bases = set(column)
    if len(unique_bases) == 1:
        conserved += 1
    else:
        variable += 1
        variable_positions.append((i+1, column))

print(f"Conserved positions : {conserved}/{alignment_length}")
print(f"Variable positions  : {variable}/{alignment_length}")
print(f"\nSNP positions (position, bases across species):")
for pos, bases in variable_positions:
    print(f"  Position {pos:3d}: {bases}")

# --- Save alignment to FASTA file ---
with open("oryza_waxy_alignment.fasta", "w") as f:
    AlignIO.write(msa, f, "fasta")
print("\n✅ Alignment saved to: oryza_waxy_alignment.fasta")