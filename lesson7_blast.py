from Bio.Blast import NCBIWWW, NCBIXML
from Bio.Seq import Seq

print("=== Lesson 7: BLAST Search from Python ===")
print("Submitting BLAST search to NCBI... (this takes 30-60 seconds)")

# A short DNA sequence from the rice Waxy gene
query_seq = "CTTCTCTGCTTGTGTTGTTCTGTTGTTCATCAGGAAGAACATCTGCAAGGTATACATATATGTTTATAATTCTTTGTTTCCCCTCTTATTCAGATCGATC"

print(f"Query sequence: {query_seq}")
print(f"Length: {len(query_seq)} bp\n")

# Run BLAST (blastn = nucleotide vs nucleotide database)
result_handle = NCBIWWW.qblast(
    program="blastn",
    database="nt",
    sequence=query_seq,
    hitlist_size=5    # Return top 5 hits
)

# Parse the results
blast_records = NCBIXML.parse(result_handle)
blast_record = next(blast_records)

print(f"=== BLAST Results ===")
print(f"Total hits found: {len(blast_record.alignments)}\n")

for i, alignment in enumerate(blast_record.alignments[:5]):
    hsp = alignment.hsps[0]  # Best scoring segment pair
    identity_pct = (hsp.identities / hsp.align_length) * 100
    print(f"Hit {i+1}: {alignment.title[:70]}")
    print(f"   Score     : {hsp.score}")
    print(f"   E-value   : {hsp.expect:.2e}")
    print(f"   Identity  : {hsp.identities}/{hsp.align_length} ({identity_pct:.1f}%)")
    print()

print("✅ BLAST complete!")