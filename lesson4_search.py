from Bio import Entrez, SeqIO

Entrez.email = "tapiwanashe@example.com"

print("=== Lesson 4: Searching NCBI by Keyword ===")

# Search for Waxy gene sequences in Oryza sativa
search_handle = Entrez.esearch(
    db="nucleotide",
    term="Oryza sativa[Organism] AND Waxy gene[Title]",
    retmax=5   # Get top 5 results
)

search_results = Entrez.read(search_handle)
search_handle.close()

print(f"Total results found: {search_results['Count']}")
print(f"Top 5 accession IDs: {search_results['IdList']}")

# Now fetch the first result automatically
first_id = search_results['IdList'][0]
print(f"\nFetching first result: {first_id}")

fetch_handle = Entrez.efetch(
    db="nucleotide",
    id=first_id,
    rettype="gb",
    retmode="text"
)

record = SeqIO.read(fetch_handle, "genbank")
fetch_handle.close()

print(f"ID          : {record.id}")
print(f"Description : {record.description}")
print(f"Organism    : {record.annotations['organism']}")
print(f"Length      : {len(record.seq)} bases")