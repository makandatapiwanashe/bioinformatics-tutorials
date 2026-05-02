from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

# === PART 1: Create a SeqRecord manually ===
dna = Seq("ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG")

record = SeqRecord(
    dna,
    id="OTU_001",
    name="RiceGene_A",
    description="Hypothetical protein from Oryza sativa, chromosome 3"
)

print("=== Lesson 2: SeqRecord ===")
print(f"ID          : {record.id}")
print(f"Name        : {record.name}")
print(f"Description : {record.description}")
print(f"Sequence    : {record.seq}")
print(f"Length      : {len(record.seq)} bases")

# === PART 2: Save the record as a FASTA file ===
with open("my_sequence.fasta", "w") as output_file:
    SeqIO.write(record, output_file, "fasta")

print("\n✅ Saved as FASTA file: my_sequence.fasta")

# === PART 3: Read it back from the FASTA file ===
print("\n=== Reading back from FASTA file ===")
for seq_record in SeqIO.parse("my_sequence.fasta", "fasta"):
    print(f"ID       : {seq_record.id}")
    print(f"Sequence : {seq_record.seq}")
    print(f"Length   : {len(seq_record.seq)}")