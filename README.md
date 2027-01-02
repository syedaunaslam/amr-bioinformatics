<h1 align="center">Antimicrobial resistance</h1>
<p align="center"><i>from the hospital ward to the active site</i></p>

<p align="center">
  <img src="https://img.shields.io/badge/R-276DC3?style=flat-square&logo=r&logoColor=white" alt="R">
  <img src="https://img.shields.io/badge/Python-3776AB?style=flat-square&logo=python&logoColor=white" alt="Python">
  <img src="https://img.shields.io/badge/Bioconductor-1f7a5a?style=flat-square" alt="Bioconductor">
  <img src="https://img.shields.io/badge/NCBI-336699?style=flat-square" alt="NCBI">
  <img src="https://img.shields.io/badge/UniProt-b3301c?style=flat-square" alt="UniProt">
  <img src="https://img.shields.io/badge/RCSB%20PDB-c8872b?style=flat-square" alt="RCSB PDB">
</p>

<p align="center">
  <b>Syed Aun Muhammad Raza Shah</b><br>
  BS Biotechnology, School of Biochemistry and Biotechnology, University of the Punjab, Lahore
</p>

<p align="center">
  <a href="AMR_Self_Paced_Study_Report.pdf"><b>Read the full write-up (PDF)</b></a> &nbsp;·&nbsp;
  <a href="ANALYSES.md">Analyses in detail</a>
</p>

---

Antimicrobial resistance was the subject of my final-year review of the literature. This is
self-paced study that returns to the same subject with **data**. It follows resistance down
through five levels — from a hospital's records to the shape of the enzyme responsible — and asks
at each one a question that can be answered with evidence.

**Nothing here is simulated.** Every dataset is public and named, every figure is produced by the
script beside it, and every caveat is stated rather than buried.

<p align="center">
  <img src="figures/tem1_structure_and_family.png" width="90%" alt="How the structure was found; the TEM-1 fold; the BLAST identity tiers">
</p>

## Results at a glance

| | Question | Folder | Tools | Result |
|:--|:--|:--|:--|:--|
| **1** | Is resistance actually rising? | [`01_resistance_trends_R`](01_resistance_trends_R) | R, `AMR`, `ggplot2` | Ciprofloxacin in *E. coli* **3.8% → 20.3%**, χ² *p* = 0.016 |
| **2** | Can routine lab data predict it? | [`02_resistance_prediction_python`](02_resistance_prediction_python) | Python, pandas, scikit-learn | Random forest, **ROC AUC 0.885**, recall 0.80 |
| **3** | How does it move between species? | [`03_sequence_alignment_python`](03_sequence_alignment_python) | Python, Biopython, NCBI | TEM-1 **100% identical** in *E. coli* and *A. baumannii* |
| **4** | What does the cell do under stress? | [`04_rnaseq_bioconductor`](04_rnaseq_bioconductor) | R/Bioconductor, `limma`, `DESeq2` | `kdpA` up ~1000× — but **the buffer-only control does the same** ([correction](#correction-january-2027-what-the-control-showed)) |
| **5** | What is the enzyme that causes it? | [`05_protein_structure_databases`](05_protein_structure_databases) | UniProt/Swiss-Prot, RCSB PDB, NCBI BLAST | Catalytic centre confirmed at **1.8 Å**; family falls into three tiers |

---

## 1 · Is resistance rising?

<img src="figures/ecoli_resistance_trend.png" width="52%" align="right" alt="Ciprofloxacin resistance over four-year periods">

2,000 clinical isolates, 2002–2017. The first-isolate rule removes the duplicate sampling that
would otherwise make one repeatedly-sampled patient look like an outbreak, leaving 271 *E. coli*.

Ciprofloxacin resistance rises from **3.8% to 20.3%** (*p* = 0.016). Gentamicin and co-trimoxazole
show no significant change over the same period — the rise is specific, not a drift in how the
laboratory reports everything.

<br clear="all">

## 2 · Can it be predicted?

<img src="figures/cip_prediction.png" width="52%" align="right" alt="ROC curve and feature importances">

A random forest predicts ciprofloxacin resistance from the rest of an isolate's susceptibility
profile and patient data: **ROC AUC 0.885**, recall **0.80** for resistant isolates.

The strongest features are the trimethoprim and co-trimoxazole results — drugs unrelated to
ciprofloxacin. That is what it looks like when resistance genes travel together on the same mobile
element: one drug's result carries information about another's.

<br clear="all">

## 3 · How does it move?

The same enzyme, TEM-1, is **100% identical** between *E. coli* and *Acinetobacter baumannii* —
two genera that are not close relatives. Identity that high between distant hosts is the signature
of a gene that moved rather than one that evolved in place. TEM-1 and TEM-2 differ by a single
substitution, **Q37K**.

## 4 · What happens under sub-lethal stress?

<img src="figures/rnaseq_mds.png" width="52%" align="right" alt="MDS plot and volcano plot">

GEO series **GSE327881** — *E. coli* MG1655 under a sub-lethal dose of an engineered endolysin.
4,639 genes across nine samples.

The strongest signal is **`kdpA`**, up roughly a thousand-fold: the high-affinity potassium uptake
system, which the cell induces when it is losing potassium. An endolysin attacks the cell wall, so
a cell struggling to hold its contents is exactly what should be expected — and the data say so
without being told to.

> That last sentence was wrong, and I found out why by going back to the same data.
> See the correction below.

<br clear="all">

**Run twice, on purpose.** The whole contrast was repeated with DESeq2, which models counts
differently from limma. The two agree: log2 fold-changes correlate at **r = 0.97**, and 97.5% of
the smaller significant set is shared. A result that survives a change of statistical model belongs
to the bacteria and not to the software.

Two models agreeing is not the same as a result being real: both were fitted to the same
comparison, and that comparison was missing its control.

### Correction (January 2027): what the control showed

The series carries a **buffer-only control** — the same strain, the same handling, the same
reference, no endolysin. I had not used it. Running the contrast against it changes the reading:

| | log2 fold change | fold |
|:--|--:|--:|
| `kdpA`, buffer-only control | 11.38 | 2,673× |
| `kdpA`, endolysin | 12.22 | 4,772× |
| **Attributable to the endolysin** | **0.84** | **1.8×** |

So `kdpA` does rise a thousand-fold — in a culture that met no endolysin at all. Across the whole
contrast, **81% of the genes I had called an endolysin response are also significant in the
control**, and the two fold-change vectors correlate at *r* = 0.84. The handling itself, not the
enzyme, drives most of what I reported.

What *is* specific to the endolysin is narrower and more interesting: the **tryptophan operon**
moves as a block, and so do the phosphate-starvation genes `psiE`, `pstS` and `phnC`. `ibpB`, a
small heat-shock chaperone, is *higher* in the control than with the enzyme.

The re-analysis, with the code and the full comparison table, is in
[sequence-analysis-toolkit / 05_rnaseq_ecoli](https://github.com/syedaunaslam/sequence-analysis-toolkit/tree/main/05_rnaseq_ecoli).

I am leaving the original text above as it was written. A result that needed a control and did not
have one is worth more as a visible mistake than as a quiet edit.

## 5 · What is the enzyme?

Swiss-Prot entry **P62593** is *reviewed* — a curator has checked every annotation against the
primary literature. It flags four active sites. PDB entry **1BTL**, the TEM-1 crystal structure at
**1.8 Å**, contains every one of them, resolved:

```
Ser70   Lys73   Ser130   Glu166   Lys234
```

A blastp search of the same sequence against Swiss-Prot returns 25 enzymes in three clean tiers —
TEM variants at 99.7–100%, the SHV enzymes at ~65%, and the carbenicillin-hydrolysing CARB and PSE
enzymes at 42–46%. The gradient from 100% down to 42% is the class A β-lactamase family seen end to
end, and it is why a sequence alone supports a prediction about which antibiotics a strain will
defeat before any of them is tested.

---

## Data

| Part | Source |
|:--|:--|
| 1, 2 | [`example_isolates`](https://msberends.github.io/AMR/), AMR package for R — 2,000 isolates from a teaching hospital, 2002–2017 |
| 3 | NCBI protein database — `AAB59737.1`, `AAP20891.1`, `CAA38429.1` |
| 4 | [GEO GSE327881](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327881) — RNA-seq, 3 × 3 |
| 5 | UniProt/Swiss-Prot `P62593` · RCSB PDB `1BTL` · NCBI BLAST vs Swiss-Prot |

## Reproducing it

```r
install.packages(c("AMR", "ggplot2", "readxl"))
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("limma", "DESeq2"))
```
```bash
pip install pandas scikit-learn matplotlib biopython openpyxl
```
```bash
Rscript  01_resistance_trends_R/amr_analysis.R
python3  02_resistance_prediction_python/predict_resistance.py
python3  03_sequence_alignment_python/tem_variants.py
Rscript  04_rnaseq_bioconductor/prepare_counts.R     # downloads from GEO first
Rscript  04_rnaseq_bioconductor/bioc_rnaseq.R
Rscript  04_rnaseq_bioconductor/deseq2_rnaseq.R      # the same contrast, second method
python3  05_protein_structure_databases/protein_analysis.py
python3  05_protein_structure_databases/blast_search.py   # queued at NCBI; can be slow
```

## Notes, stated rather than buried

- **Part 4 data.** GEO supplies this series as a file named *Normalized_counts*. Its values are
  integers, so DESeq2 accepts them, but DESeq2 is written for raw counts and normalises them
  itself. The agreement between the two methods should be read with that in mind.
- **Part 1 grouping.** Resistance is grouped into four-year periods because a single year holds
  only about seventeen first isolates — too few for a stable percentage.
- **Level of the work.** These are self-taught exercises on public data, not research of
  publication standard. The code runs, the results are reproducible, and nothing in them is
  simulated.

---

<p align="center"><sub>
Self-paced study · all data public and cited · Lahore, Pakistan
</sub></p>
