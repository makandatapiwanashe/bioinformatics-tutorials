from Bio import Entrez, SeqIO

# Always tell NCBI who you are (use your real email)
Entrez.email = "tapiwanashemakanda@gmail.com"

print("=== Lesson 3: Fetching Real DNA from NCBI ===")

# Fetch a real Oryza sativa (rice) gene from NCBI
# This is the Waxy gene — controls starch in rice grains
accession = "X53694"

print(f"Fetching accession: {accession} (Rice Waxy gene)...")

handle = Entrez.efetch(
    db="nucleotide",
    id=accession,
    rettype="gb",
    retmode="text"
)

record = SeqIO.read(handle, "genbank")
handle.close()

print(f"\nID          : {record.id}")
print(f"Name        : {record.name}")
print(f"Description : {record.description}")
print(f"Length      : {len(record.seq)} bases")
print(f"First 100bp : {record.seq[:100]}")

# Show annotations
print(f"\nOrganism    : {record.annotations['organism']}")
print(f"Taxonomy    : {record.annotations['taxonomy'][:3]}")