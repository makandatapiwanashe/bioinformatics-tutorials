from Bio import Entrez, SeqIO

Entrez.email = "tapiwanashe@example.com"

print("=== Lesson 10: Parsing GenBank Features ===\n")

# Fetch the rice Waxy gene full GenBank record
handle = Entrez.efetch(
    db="nucleotide",
    id="X53694",
    rettype="gb",
    retmode="text"
)

record = SeqIO.read(handle, "genbank")
handle.close()

print(f"Gene       : {record.name}")
print(f"Organism   : {record.annotations['organism']}")
print(f"Length     : {len(record.seq)} bp")
print(f"Features   : {len(record.features)} total\n")

# --- List all features ---
print("--- All Features in This Record ---")
for feature in record.features:
    print(f"  Type: {feature.type:<15} Location: {feature.location}")

# --- Extract only CDS features ---
print("\n--- CDS Features (Coding Sequences Only) ---")
for feature in record.features:
    if feature.type == "CDS":
        print(f"Location : {feature.location}")

        # Get qualifiers (annotations on the feature)
        if "product" in feature.qualifiers:
            print(f"Product  : {feature.qualifiers['product'][0]}")
        if "protein_id" in feature.qualifiers:
            print(f"Protein ID: {feature.qualifiers['protein_id'][0]}")

        # Extract the actual CDS sequence
        cds_seq = feature.extract(record.seq)
        print(f"CDS seq  : {cds_seq[:60]}... ({len(cds_seq)} bp)")

        # Translate to protein
        protein = cds_seq.translate(to_stop=True)
        print(f"Protein  : {protein[:30]}... ({len(protein)} aa)")

# --- Extract exon features ---
print("\n--- Exon Features ---")
exon_count = 0
for feature in record.features:
    if feature.type == "exon":
        exon_count += 1
        exon_seq = feature.extract(record.seq)
        print(f"Exon {exon_count}: {feature.location} | {len(exon_seq)} bp")

print(f"\nTotal exons found: {exon_count}")
print(f"\n✅ GenBank parsing complete!")