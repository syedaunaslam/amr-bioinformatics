"""
What else looks like TEM-1? A BLAST search against Swiss-Prot.

Sequence similarity is how an unknown gene gets a name. Running the TEM-1
protein against the curated Swiss-Prot database asks which other reviewed
proteins share its ancestry, and how far that family reaches.

Tools: Python, Biopython (NCBIWWW / NCBIXML), NCBI BLAST web service
"""
from Bio.Blast import NCBIWWW, NCBIXML
from Bio import SeqIO
import time

rec = SeqIO.read("TEM1_P62593.fasta", "fasta")
print(f"Query: {rec.id}  ({len(rec.seq)} aa)")
print("Submitting blastp against Swiss-Prot. This runs on NCBI's servers and")
print("usually takes one to three minutes.\n")

t0 = time.time()
handle = NCBIWWW.qblast("blastp", "swissprot", str(rec.seq), hitlist_size=25)
record = NCBIXML.read(handle)
handle.close()
print(f"Returned in {time.time()-t0:.0f} s. {len(record.alignments)} hits.\n")

print(f"{'Accession':<14}{'Identity':>9}{'Cover':>8}{'E-value':>12}  Description")
print("-" * 100)
qlen = len(rec.seq)
rows = []
for aln in record.alignments:
    hsp = aln.hsps[0]
    ident = 100 * hsp.identities / hsp.align_length
    cover = 100 * (hsp.query_end - hsp.query_start + 1) / qlen
    title = aln.title.split(">")[0]
    acc = title.split("|")[1] if "|" in title else title[:12]
    desc = title.split(" ", 1)[1][:58] if " " in title else ""
    rows.append((acc, ident, cover, hsp.expect, desc))
    print(f"{acc:<14}{ident:8.1f}%{cover:7.0f}%{hsp.expect:12.1e}  {desc}")

print("-" * 100)
near = [r for r in rows if r[1] >= 95]
mid  = [r for r in rows if 40 <= r[1] < 95]
far  = [r for r in rows if r[1] < 40]
print(f"\n{len(near)} hits above 95% identity, {len(mid)} between 40 and 95%, {len(far)} below 40%.")
print("""
Reading of the result
  The hits at very high identity are the TEM family itself: the same enzyme
  carried by different bacteria. Below them sit the other class A
  beta-lactamases, similar enough to share the fold and the catalytic serine
  but different enough to have their own substrate preferences. A search like
  this is how a newly sequenced resistance gene is placed in that picture, and
  how a prediction is made about which antibiotics it will defeat before any
  of them is tested.
""")
