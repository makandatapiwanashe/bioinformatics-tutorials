from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from Bio.Align import PairwiseAligner
from collections import Counter
from datetime import datetime

Entrez.email = "tapiwanashe@example.com"

# ============================================================
# CONFIGURATION — change the accession here to analyse any gene
# ============================================================
ACCESSION   = "X53694"
GENE_NAME   = "Oryza sativa Waxy gene (GBSSI)"
OUTPUT_FILE = f"gene_report_{ACCESSION}.txt"

# E. coli rare codons and their preferred replacements
ECOLI_RARE = {
    "ATA": "ATT", "AGA": "CGT", "AGG": "CGT",
    "CTA": "CTG", "CGA": "CGT", "CGG": "CGT"
}

def run_pipeline(accession, gene_name):
    report = []
    report.append("=" * 65)
    report.append(f"  GENE ANALYSIS REPORT")
    report.append(f"  Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    report.append(f"  Accession : {accession}")
    report.append(f"  Gene      : {gene_name}")
    report.append("=" * 65)

    # --- STEP 1: Fetch from NCBI ---
    print(f"[1/7] Fetching {accession} from NCBI...")
    handle = Entrez.efetch(db="nucleotide", id=accession,
                           rettype="gb", retmode="text")
    record = SeqIO.read(handle, "genbank")
    handle.close()

    report.append(f"\n--- SECTION 1: Gene Overview ---")
    report.append(f"Record ID   : {record.id}")
    report.append(f"Organism    : {record.annotations.get('organism', 'N/A')}")
    report.append(f"Total length: {len(record.seq)} bp")
    report.append(f"Total features: {len(record.features)}")

    # --- STEP 2: Extract CDS ---
    print("[2/7] Extracting CDS and features...")
    cds_seq   = None
    exon_count  = 0
    intron_count = 0
    for feature in record.features:
        if feature.type == "CDS":
            cds_seq = feature.extract(record.seq)
        elif feature.type == "exon":
            exon_count += 1
        elif feature.type == "intron":
            intron_count += 1

    report.append(f"\n--- SECTION 2: Gene Structure ---")
    report.append(f"Exons   : {exon_count}")
    report.append(f"Introns : {intron_count}")
    report.append(f"CDS length : {len(cds_seq)} bp ({len(cds_seq)//3} codons)")
    coding_pct = (len(cds_seq) / len(record.seq)) * 100
    report.append(f"Coding DNA : {coding_pct:.1f}% of total gene")
    report.append(f"Non-coding : {100 - coding_pct:.1f}% (introns + UTR + regulatory)")

    # --- STEP 3: Translation ---
    print("[3/7] Translating CDS to protein...")
    protein = cds_seq.translate(to_stop=True)
    report.append(f"\n--- SECTION 3: Protein ---")
    report.append(f"Length         : {len(protein)} amino acids")
    report.append(f"First 60 aa    : {protein[:60]}")
    report.append(f"Last  20 aa    : {protein[-20:]}")
    mw_estimate = len(protein) * 110
    report.append(f"Estimated MW   : ~{mw_estimate/1000:.1f} kDa")

    # --- STEP 4: Codon usage ---
    print("[4/7] Analysing codon usage...")
    codons = [str(cds_seq[i:i+3]) for i in range(0, len(cds_seq)-2, 3)]
    codon_counts = Counter(codons)
    total = len(codons)
    gc_count = sum(1 for b in str(cds_seq) if b in "GC")
    gc_pct = (gc_count / len(cds_seq)) * 100
    report.append(f"\n--- SECTION 4: Codon Usage ---")
    report.append(f"Total codons    : {total}")
    report.append(f"Unique codons   : {len(codon_counts)}/64")
    report.append(f"Overall GC%     : {gc_pct:.1f}%")
    report.append(f"Top 5 codons:")
    for codon, count in codon_counts.most_common(5):
        aa = CodonTable.standard_dna_table.forward_table.get(codon, "Stop")
        report.append(f"  {codon} ({aa}): {count} times ({count/total*100:.1f}%)")

    # --- STEP 5: Rare codon check ---
    print("[5/7] Checking rare codons for E. coli expression...")
    rare_found = {c: codons.count(c) for c in ECOLI_RARE if codons.count(c) > 0}
    report.append(f"\n--- SECTION 5: E. coli Expression Check ---")
    if rare_found:
        total_rare = sum(rare_found.values())
        report.append(f"⚠️  Rare codons found: {total_rare} total replacements needed")
        for codon, count in rare_found.items():
            aa = CodonTable.standard_dna_table.forward_table.get(codon, "?")
            report.append(f"  {codon} ({aa}): {count} → replace with {ECOLI_RARE[codon]}")
    else:
        report.append(f"✅ No rare codons found — ready for E. coli expression!")

    # --- STEP 6: Codon optimization ---
    print("[6/7] Performing codon optimization...")
    optimized = "".join(ECOLI_RARE.get(c, c) for c in codons)
    opt_protein = Seq(optimized).translate(to_stop=True)
    report.append(f"\n--- SECTION 6: Codon Optimization ---")
    report.append(f"Replacements made     : {sum(rare_found.values())}")
    report.append(f"Protein integrity     : {'✅ IDENTICAL' if protein == opt_protein else '❌ CHANGED — check!'}")
    report.append(f"Optimized sequence saved to: {accession}_optimized.fasta")
    with open(f"{accession}_optimized.fasta", "w") as f:
        f.write(f">{accession}_ecoli_optimized | {gene_name}\n{optimized}\n")

    # --- STEP 7: Key residues scan ---
    print("[7/7] Scanning for key catalytic residues...")
    catalytic = {'S': [], 'H': [], 'D': [], 'C': [], 'K': []}
    for i, aa in enumerate(str(protein)):
        if aa in catalytic:
            catalytic[aa].append(i+1)
    report.append(f"\n--- SECTION 7: Key Residue Positions ---")
    report.append(f"(First 10 positions of each catalytic residue type)")
    for aa, positions in catalytic.items():
        aa_names = {'S':'Serine','H':'Histidine','D':'Aspartate','C':'Cysteine','K':'Lysine'}
        report.append(f"  {aa} ({aa_names[aa]}): {positions[:10]}{'...' if len(positions)>10 else ''} ({len(positions)} total)")

    # --- Write report ---
    report.append(f"\n{'='*65}")
    report.append(f"  END OF REPORT — {ACCESSION} | {datetime.now().strftime('%Y-%m-%d')}")
    report.append(f"{'='*65}")
    with open(OUTPUT_FILE, "w", encoding="utf-8") as f:
        f.write("\n".join(report))

    print(f"\n✅ Report written to: {OUTPUT_FILE}")
    print("\n".join(report))

# Run the pipeline
run_pipeline(ACCESSION, GENE_NAME)