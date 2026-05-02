from Bio.Seq import Seq
from Bio.Restriction import EcoRI, BamHI, HindIII, RestrictionBatch, Analysis

print("=== Lesson 6: Restriction Enzyme Digestion ===")

dna = Seq("AAGCTTGCATGCGAATTCACTGGCCGTCGTTTTACAGGATCCGTAATACGACTCACTATAGGG")

print(f"DNA sequence : {dna}")
print(f"Length       : {len(dna)} bp\n")

print("--- EcoRI digestion (cuts at GAATTC) ---")
ecori_cuts = EcoRI.catalyze(dna)
print(f"Fragments: {ecori_cuts}")
print(f"Number of fragments: {len(ecori_cuts)}\n")

print("--- BamHI digestion (cuts at GGATCC) ---")
bamhi_cuts = BamHI.catalyze(dna)
print(f"Fragments: {bamhi_cuts}")
print(f"Number of fragments: {len(bamhi_cuts)}\n")

print("--- Double digestion: EcoRI + BamHI ---")
rb = RestrictionBatch([EcoRI, BamHI])
analysis = Analysis(rb, dna, linear=True)
result = analysis.full()
for enzyme, sites in result.items():
    if sites:
        print(f"{enzyme} cuts at positions: {sites}")

print("\n--- Cut site positions ---")
print(f"EcoRI cuts at position : {EcoRI.search(dna)}")
print(f"BamHI cuts at position : {BamHI.search(dna)}")
print(f"HindIII cuts at position: {HindIII.search(dna)}")