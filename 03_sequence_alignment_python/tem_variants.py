"""
The same resistance gene in different bacteria: comparing TEM beta-lactamases.

TEM beta-lactamase is the enzyme behind most ampicillin resistance in
Escherichia coli. If the same enzyme is found, essentially unchanged, in
unrelated species, that is evidence the gene has moved between them rather
than evolved separately in each.

Data : protein sequences downloaded live from NCBI
Tools: Python, Biopython (Entrez for retrieval, PairwiseAligner for alignment)
"""

from Bio import Entrez, SeqIO, Align
import io, time

Entrez.email = "syedaunaslam@gmail.com"      # NCBI asks callers to identify themselves

RECORDS = {
    "AAB59737.1": "TEM-1  (cloning vector pBR322, from E. coli)",
    "AAP20891.1": "TEM-1  (Acinetobacter baumannii)",
    "CAA38429.1": "TEM-2  (Pseudomonas aeruginosa)",
}

# STEP 1 -- download the real sequences from NCBI.
seqs = {}
for acc, label in RECORDS.items():
    handle = Entrez.efetch(db="protein", id=acc, rettype="fasta", retmode="text")
    rec = SeqIO.read(io.StringIO(handle.read()), "fasta")
    handle.close()
    seqs[acc] = rec
    print(f"{acc:<14} {len(rec.seq):>4} aa   {label}")
    time.sleep(0.5)                           # be polite to the NCBI servers

# STEP 2 -- align every pair and count the differences.
aligner = Align.PairwiseAligner()
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5
aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

accs = list(seqs)
print("\nPairwise comparison")
print("-" * 72)
for i in range(len(accs)):
    for j in range(i + 1, len(accs)):
        a, b = seqs[accs[i]], seqs[accs[j]]
        aln = aligner.align(a.seq, b.seq)[0]
        top, bot = aln[0], aln[1]
        same = sum(1 for x, y in zip(top, bot) if x == y and x != "-")
        identity = 100 * same / max(len(a.seq), len(b.seq))

        # STEP 3 -- where exactly do they differ?
        diffs, pos = [], 0
        for x, y in zip(top, bot):
            if x != "-":
                pos += 1
            if x != y and x != "-" and y != "-":
                diffs.append(f"{x}{pos}{y}")

        print(f"{accs[i]} vs {accs[j]}   identity {identity:5.1f}%   "
              f"{len(diffs)} substitution(s)")
        if diffs:
            print(f"    {', '.join(diffs)}")
print("-" * 72)

# STEP 4 -- what does this mean?
print("""
Reading of the result
  The two TEM-1 sequences come from Escherichia coli and from Acinetobacter
  baumannii, which are not close relatives. An enzyme that is identical, or
  almost identical, in both is far more easily explained by the gene moving
  between the species on a plasmid than by each species arriving at the same
  protein independently. This is the mechanism that makes resistance a shared
  problem rather than a local one.

  TEM-2 differs from TEM-1 at a small number of positions. Single substitutions
  of this kind are what separate the ordinary TEM enzymes from the
  extended-spectrum variants that defeat the later cephalosporins, which is why
  the exact position of a change matters as much as the number of changes.
""")
