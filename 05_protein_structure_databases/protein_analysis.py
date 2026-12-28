"""
From the gene to the protein: TEM-1 beta-lactamase in the reference databases.

TEM-1 is the enzyme behind most ampicillin resistance in Escherichia coli.
This part of the project looks it up where biology actually keeps its
reference knowledge: UniProt/Swiss-Prot for the curated annotation, and the
Protein Data Bank for the experimentally solved structure.

Tools: Python, requests, Biopython (PDB parser)
"""
import requests, json, io
from Bio.PDB import PDBParser, PPBuilder

ACC, PDB_ID = "P62593", "1BTL"

# ---------------------------------------------------------------- UniProt
print("=" * 70)
print("UniProt / Swiss-Prot entry", ACC)
print("=" * 70)
u = requests.get(f"https://rest.uniprot.org/uniprotkb/{ACC}.json", timeout=60).json()

print("Protein     :", u["proteinDescription"]["recommendedName"]["fullName"]["value"])
print("Gene        :", u["genes"][0]["geneName"]["value"])
print("Organism    :", u["organism"]["scientificName"])
print("Reviewed    :", u["entryType"], "<- Swiss-Prot entries are manually curated")
print("Length      :", u["sequence"]["length"], "aa")
print("EC number   :", u["proteinDescription"]["recommendedName"].get("ecNumbers", [{}])[0].get("value", "-"))

# The features are the part worth reading: they say which residues do the work.
print("\nAnnotated features of interest")
for f in u.get("features", []):
    if f["type"] in ("Active site", "Binding site", "Signal", "Chain", "Site"):
        loc = f["location"]
        s, e = loc["start"]["value"], loc["end"]["value"]
        span = f"{s}" if s == e else f"{s}-{e}"
        print(f"  {f['type']:<14} {span:<10} {f.get('description','')}")

kw = [k["name"] for k in u.get("keywords", [])]
print("\nKeywords    :", ", ".join(kw))
seq = u["sequence"]["value"]

# ------------------------------------------------------------ PDB structure
print("\n" + "=" * 70)
print("Protein Data Bank entry", PDB_ID)
print("=" * 70)
meta = requests.get(f"https://data.rcsb.org/rest/v1/core/entry/{PDB_ID}", timeout=60).json()
print("Title       :", meta["struct"]["title"])
print("Method      :", meta["exptl"][0]["method"])
res = meta.get("rcsb_entry_info", {}).get("resolution_combined", ["-"])[0]
print("Resolution  :", res, "A")
print("Deposited   :", meta["rcsb_accession_info"]["deposit_date"][:10])

pdb_text = requests.get(f"https://files.rcsb.org/download/{PDB_ID}.pdb", timeout=120).text
structure = PDBParser(QUIET=True).get_structure(PDB_ID, io.StringIO(pdb_text))
chain = list(structure[0])[0]
residues = [r for r in chain if r.id[0] == " "]
print(f"\nChain {chain.id}: {len(residues)} residues resolved in the crystal")

# The catalytic serine is what the penicillins are destroyed by, and what the
# inhibitors are designed to block. Check it is where the annotation says.
for num in (70, 73, 130, 166, 234):
    try:
        r = chain[num]
        print(f"  residue {num:<4} {r.get_resname()}")
    except KeyError:
        print(f"  residue {num:<4} not resolved")

# Simple structural description, computed rather than quoted.
import numpy as np
ca = np.array([r["CA"].coord for r in residues if "CA" in r])
print(f"\nSize of the folded protein (CA atoms):")
print(f"  bounding box : {np.ptp(ca,axis=0).round(1)} A")
print(f"  radius of gyration : {np.sqrt(((ca-ca.mean(0))**2).sum(1).mean()).round(1)} A")

with open("TEM1_P62593.fasta", "w") as fh:
    fh.write(f">{ACC} TEM-1 beta-lactamase [Swiss-Prot]\n")
    for i in range(0, len(seq), 60):
        fh.write(seq[i:i+60] + "\n")
print(f"\nSaved TEM1_P62593.fasta ({len(seq)} aa) for the BLAST search")
