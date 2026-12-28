# Three small analyses

Each one is a complete piece of work: a real dataset, a real method, a result
that can be checked, and an honest reading of what it does and does not show.

---

## 1. Has resistance in *Escherichia coli* increased over time?

**Tools:** R, the `AMR` package, `ggplot2`
**Data:** `example_isolates` — 2,000 isolates from a teaching hospital, 2002–2017
**Files:** `amr_analysis.R`, `ecoli_resistance_trend.png`, `results.txt`

Applied the standard *first isolate* rule so repeated samples from one patient
are not counted several times, kept the 271 *E. coli* isolates, grouped the
years into four-year periods because a single year held too few isolates for a
stable percentage, and tested the first period against the last.

| Antibiotic | 2002–2005 | 2014–2017 | p |
|---|---|---|---|
| Ciprofloxacin | 3.8% | 20.3% | **0.016** |
| Gentamicin | 0.0% | 5.1% | 0.245 |
| Co-trimoxazole | 28.6% | 36.7% | 0.422 |

**Ciprofloxacin resistance rose five-fold and the rise is significant.** The
other three did not change significantly, and I have reported them that way
rather than drawing four rising curves. Rising fluoroquinolone resistance in
*E. coli* is a documented international problem, so the finding is consistent
with what is already known.

---

## 2. Can ciprofloxacin resistance be predicted from the rest of the record?

**Tools:** Python, pandas, scikit-learn, matplotlib
**Data:** the same isolates, exported to CSV
**Files:** `predict_resistance.py`, `cip_prediction.png`, `ml_results.txt`

The question is not whether a model could replace laboratory testing. It is
whether the information a laboratory already holds — patient, organism, and the
results for *other* antibiotics — carries a usable signal about ciprofloxacin.

976 isolates had been tested; 17.1% were resistant. Features were the patient's
age, sex, ward, organism, Gram stain, and twelve other antibiotic results, with
"not tested" kept as its own category because the decision to test a drug is
itself informative. Trained a random forest on 70% and evaluated on the unseen 30%.

| | result |
|---|---|
| Baseline (always predict susceptible) | 82.9% accuracy |
| Random forest | 79.2% accuracy, **ROC AUC 0.885** |
| Recall for resistant isolates | **0.800** |
| Precision for resistant isolates | 0.440 |

**The model is less accurate than the baseline, and that is the interesting
part.** The baseline reaches 82.9% by never predicting resistance at all, so it
catches none of the resistant isolates. The random forest gives up some accuracy
and in exchange finds 80% of them. Which of the two is better depends entirely
on the cost of missing a resistant infection against the cost of a false alarm,
and that is a clinical judgement rather than a statistical one.

The most informative features were resistance to trimethoprim and to
co-trimoxazole, then amoxicillin/clavulanate, then the patient's age. In other
words the signal is **co-resistance** — resistances travel together, often on
the same mobile element — which is a known pattern and not an artefact of the model.

---

## 3. The same resistance gene in different bacteria

**Tools:** Python, Biopython (`Entrez` for retrieval, `PairwiseAligner` with BLOSUM62)
**Data:** protein sequences downloaded live from NCBI
**Files:** `tem_variants.py`, `tem_results.txt`

TEM beta-lactamase is the enzyme behind most ampicillin resistance in *E. coli*.
Downloaded three real sequences and aligned every pair:

| Comparison | Identity | Substitutions |
|---|---|---|
| TEM-1 (*E. coli*, pBR322) vs TEM-1 (*Acinetobacter baumannii*) | **100.0%** | none |
| TEM-1 vs TEM-2 (*Pseudomonas aeruginosa*) | 99.7% | **Q37K** |

**The same enzyme, with no differences at all, in two unrelated genera.** That is
far more easily explained by the gene moving between species on a plasmid than
by each species arriving at the same 286-amino-acid protein independently. This
is the mechanism that makes resistance a shared problem rather than a local one.

TEM-2 differs by a single substitution. The position is reported here as Q37K
from the start of the precursor protein; in the Ambler numbering used in the
beta-lactamase literature the same change is written Q39K. Single substitutions
of this kind are what separate ordinary TEM enzymes from the extended-spectrum
variants that defeat later cephalosporins, so the position of a change matters
as much as the number of changes.

---

## How to run them

```bash
# 1
install.packages(c("AMR", "ggplot2"));  Rscript amr_analysis.R
# 2 and 3
pip install pandas scikit-learn matplotlib biopython
python3 predict_resistance.py
python3 tem_variants.py
```

---

## 4. What does *E. coli* switch on when it survives a sub-lethal dose?

**Tools:** R, **Bioconductor** (`limma`, `DESeq2`), `readxl`
**Data:** GEO series **GSE327881**, downloaded live from NCBI — *E. coli* MG1655
exposed to a sub-lethal dose of the engineered endolysin LNT113; RNA-seq,
three groups of three replicates
**Files:** `prepare_counts.R`, `bioc_rnaseq.R`, `deseq2_rnaseq.R`,
`rnaseq_mds.png`, `deg_T_vs_NC.csv`, `deg_L_vs_NC.csv`, `bioc_results.txt`,
`deseq2_T_vs_NC.csv`, `deseq2_L_vs_NC.csv`, `deseq2_results.txt`

Sub-lethal exposure is the condition that matters most for resistance: a dose
that fails to kill gives the bacterium both the pressure and the opportunity to
adapt. This dataset asks what the cell actually does in that window.

Built a gene-by-sample matrix from the nine samples (4,639 genes), removed genes
barely detected in any sample (4,194 kept), normalised for sequencing depth,
and fitted a linear model with empirical Bayes moderation — the standard limma
workflow — comparing each treated group against the untreated control.

| Comparison | Up | Down | threshold |
|---|---|---|---|
| Treated vs control | 741 | 967 | adj. p < 0.05, \|log2FC\| > 1 |
| Second condition vs control | 755 | 578 | same |

**The strongest signal in both comparisons is `kdpA`**, up roughly 10 to 11 on a
log2 scale — a thousand-fold or more. KdpA is part of the high-affinity
potassium uptake system, which *E. coli* induces when it is losing potassium.
An endolysin attacks the cell wall, so a cell struggling to hold its potassium
is exactly what one would expect, and the data say so without being asked.
Alongside it `nrdH` and `nrdI` rise, and envelope-related genes including `cpxA`
and the murein endopeptidase `mepA` fall.

### The same question asked a second way

A single method can produce a result that belongs to the method. So the whole
contrast was repeated with **DESeq2**, which models counts with a negative
binomial distribution rather than transforming them first, and the two were
compared gene by gene.

| | limma | DESeq2 | shared |
|---|---|---|---|
| Treated vs control | 1,697 | 1,982 | 1,654 (97.5%) |
| Second condition vs control | 1,326 | 1,542 | 1,230 (92.8%) |

The log2 fold-changes correlate at **r = 0.967** and **r = 0.969**, and `kdpA`
is the top gene under both methods (padj 2.9 × 10⁻⁹⁹ and 8.0 × 10⁻¹¹⁴ in
DESeq2). Two methods built on different assumptions picking out the same genes
is the reason to run the comparison twice.

One caveat worth stating plainly: GEO supplies this series as a file named
"Normalized_counts". Its values are integers, so DESeq2 will accept them, but
DESeq2 is designed for raw counts and performs its own normalisation. The
agreement above should be read with that in mind.

