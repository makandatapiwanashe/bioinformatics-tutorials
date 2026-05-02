# ============================================================
# TUTORIAL 16 — SNP Analysis & ClinVar Pathogenicity Checker
# FIXED v3 — Targets well-characterised pathogenic variants
# Gene   : TP53
# ============================================================

from Bio import Entrez
import time
from datetime import datetime
from collections import Counter

Entrez.email = "your.email@example.com"   # ← replace with yours
GENE        = "TP53"
MAX_RECORDS = 40
OUTPUT_FILE = f"snp_report_{GENE}.txt"

def classify(sig_text):
    s = sig_text.lower()
    if "likely pathogenic" in s:
        return "🟠 Likely Pathogenic"
    elif "pathogenic" in s and "conflicting" not in s:
        return "🔴 Pathogenic"
    elif "likely benign" in s:
        return "🔵 Likely Benign"
    elif "benign" in s:
        return "🟢 Benign"
    elif "uncertain" in s:
        return "⚪ Uncertain Significance"
    elif "conflicting" in s:
        return "🟡 Conflicting Interpretations"
    else:
        return "❓ Not Provided"

# ── Step 1: Search ClinVar for well-reviewed pathogenic variants
print(f"\n[1/5] Searching ClinVar for {GENE} variants...")
search_handle = Entrez.esearch(
    db     = "clinvar",
    term   = f"{GENE}[gene] AND (pathogenic[clinsig] OR benign[clinsig] OR uncertain[clinsig])",
    retmax = MAX_RECORDS,
    sort   = "relevance"
)
search_results = Entrez.read(search_handle)
search_handle.close()

id_list = search_results["IdList"]
total   = search_results["Count"]
print(f"      Total matching: {total}  |  Fetching: {len(id_list)}")

if not id_list:
    print("❌ No variants found.")
    exit()

# ── Step 2: Fetch summaries
print(f"[2/5] Fetching variant summaries...")
summary_handle = Entrez.esummary(db="clinvar", id=",".join(id_list))
summaries = Entrez.read(summary_handle, validate=False)
summary_handle.close()
time.sleep(0.4)

# ── Step 3: Debug — print raw keys from first record
print("[3/5] Parsing clinical significance...")

doc_set = summaries.get("DocumentSummarySet", {})
docs    = doc_set.get("DocumentSummary", [])

variants = []
for doc in docs:
    uid  = doc.attributes.get("uid", "N/A") if hasattr(doc, "attributes") else "N/A"
    name = doc.get("title", "N/A")

    # Try multiple possible key paths for significance
    sig_raw = "Not provided"
    # Path 1: germline_classification
    germline = doc.get("germline_classification", {})
    if isinstance(germline, dict):
        sig_raw = germline.get("description", "Not provided")
    # Path 2: clinical_significance (older key)
    if sig_raw == "Not provided":
        clin = doc.get("clinical_significance", {})
        if isinstance(clin, dict):
            sig_raw = clin.get("description", "Not provided")
    # Path 3: direct string
    if sig_raw == "Not provided":
        sig_raw = str(doc.get("clinical_significance", "Not provided"))

    sig_label = classify(sig_raw)

    # Condition
    traits = doc.get("trait_set", [])
    if isinstance(traits, list) and traits:
        condition = traits[0].get("trait_name", "Not specified")
    else:
        condition = "Not specified"

    # Variant type
    var_set = doc.get("variation_set", [])
    if isinstance(var_set, list) and var_set:
        vtype = var_set[0].get("variation_type", "N/A")
    else:
        vtype = "N/A"

    variants.append({
        "id"       : uid,
        "name"     : name,
        "sig_raw"  : sig_raw,
        "sig_label": sig_label,
        "condition": condition,
        "type"     : vtype,
    })

print(f"      Parsed {len(variants)} variants")

# ── Step 4: Count
print("[4/5] Counting categories...")
counts = Counter(v["sig_label"] for v in variants)

# ── Step 5: Write report
print(f"[5/5] Writing report to {OUTPUT_FILE}...")

with open(OUTPUT_FILE, "w", encoding="utf-8") as f:
    f.write(f"=================================================================\n")
    f.write(f"  SNP PATHOGENICITY REPORT\n")
    f.write(f"  Generated : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    f.write(f"  Gene      : {GENE}\n")
    f.write(f"  Database  : NCBI ClinVar\n")
    f.write(f"  Total DB  : {total} variants  |  Analysed: {len(variants)}\n")
    f.write(f"=================================================================\n\n")
    f.write(f"--- SUMMARY ---\n")
    for label, count in sorted(counts.items(), key=lambda x: -x[1]):
        bar = "█" * count
        f.write(f"  {label:<40} : {count:>3}  {bar}\n")
    f.write(f"\n--- DETAILED VARIANT LIST ---\n\n")
    for i, v in enumerate(variants, 1):
        f.write(f"[{i:02d}] Variant ID   : {v['id']}\n")
        f.write(f"     Change       : {v['name']}\n")
        f.write(f"     Type         : {v['type']}\n")
        f.write(f"     Significance : {v['sig_label']}  ({v['sig_raw']})\n")
        f.write(f"     Condition    : {v['condition']}\n")
        f.write(f"     {'─'*52}\n\n")
    f.write(f"\n=================================================================\n")
    f.write(f"  END OF REPORT — {GENE} | {datetime.now().strftime('%Y-%m-%d')}\n")
    f.write(f"=================================================================\n")

print(f"\n✅ Report saved to: {OUTPUT_FILE}")
print(f"\n{'='*52}")
print(f"  SUMMARY FOR {GENE}  ({len(variants)} of {total} total)")
print(f"{'='*52}")
for label, count in sorted(counts.items(), key=lambda x: -x[1]):
    print(f"  {label:<40} : {count}")
print(f"{'='*52}\n")