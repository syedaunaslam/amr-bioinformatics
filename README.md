# Antimicrobial resistance, from the hospital ward to the active site

Syed Aun Muhammad Raza Shah — BS Biotechnology, University of the Punjab, Lahore

**Full write-up: [AMR_Self_Paced_Study_Report.pdf](AMR_Self_Paced_Study_Report.pdf)**

Antimicrobial resistance was the subject of my final-year review of the
literature. This is self-paced study that returns to the same subject with
data. It follows resistance down through five levels, from a hospital's
records to the shape of the enzyme responsible, and asks a question that can
be answered with evidence at each one.

| | Analysis | Folder | Language / tools | Headline result |
|---|---|---|---|---|
| 1 | Resistance trends in *E. coli*, 2002–2017 | [`01_resistance_trends_R`](01_resistance_trends_R) | **R**, `AMR`, `ggplot2` | Ciprofloxacin 3.8% → 20.3%, p = 0.016 |
| 2 | Predicting ciprofloxacin resistance | [`02_resistance_prediction_python`](02_resistance_prediction_python) | **Python**, pandas, scikit-learn | ROC AUC 0.885; recall 0.80 for resistant isolates |
| 3 | The same resistance gene in two genera | [`03_sequence_alignment_python`](03_sequence_alignment_python) | **Python**, Biopython, **NCBI** | TEM-1 identical in *E. coli* and *A. baumannii*; TEM-1 vs TEM-2 differ by Q37K |
| 4 | Response to sub-lethal antibacterial stress | [`04_rnaseq_bioconductor`](04_rnaseq_bioconductor) | **R / Bioconductor**, `limma`, `DESeq2`, NCBI GEO | `kdpA` induced ~1000-fold; two methods agree, r = 0.97 |
| 5 | The enzyme itself: annotation, structure and family | [`05_protein_structure_databases`](05_protein_structure_databases) | **Python**, **UniProt/Swiss-Prot**, **RCSB PDB**, **NCBI BLAST**, Biopython | Ser70–Lys73–Ser130–Glu166 catalytic centre confirmed at 1.8 Å; blastp places TEM-1 in its family across three tiers |

The numbering above is the numbering used in the report, and each number is
the folder of the same name.

### Where each database is used

| Resource | Used in | Script |
|---|---|---|
| **NCBI** protein database (Entrez) | Part 3 | [`03_sequence_alignment_python/tem_variants.py`](03_sequence_alignment_python/tem_variants.py) |
| **NCBI GEO** | Part 4 | [`04_rnaseq_bioconductor/prepare_counts.R`](04_rnaseq_bioconductor/prepare_counts.R) |
| **UniProt / Swiss-Prot** (`P62593`) | Part 5 | [`05_protein_structure_databases/protein_analysis.py`](05_protein_structure_databases/protein_analysis.py) |
| **RCSB PDB** structure (`1BTL`, 1.8 Å) | Part 5 | [`05_protein_structure_databases/protein_analysis.py`](05_protein_structure_databases/protein_analysis.py) |
| **NCBI BLAST** (blastp vs Swiss-Prot) | Part 5 | [`05_protein_structure_databases/blast_search.py`](05_protein_structure_databases/blast_search.py) → [`blast_results.txt`](05_protein_structure_databases/blast_results.txt) |



## Data

Nothing here is simulated.

- **1 and 2** — `example_isolates` from the [AMR package for R](https://msberends.github.io/AMR/): 2,000 isolates from a teaching hospital, 2002–2017
- **3** — protein sequences downloaded live from NCBI (`AAB59737.1`, `AAP20891.1`, `CAA38429.1`)
- **4** — [GEO series GSE327881](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327881): *E. coli* MG1655 under sub-lethal endolysin exposure, RNA-seq, 3 × 3
- **5** — UniProt/Swiss-Prot `P62593`; RCSB Protein Data Bank `1BTL`; NCBI BLAST against the curated Swiss-Prot database

## One check worth stating

Part 4 runs the same contrast twice, once with limma-trend and once with
DESeq2, which model the data differently. They agree: the log2 fold-changes
correlate at r = 0.97, and 97.5% of the smaller significant set is shared.
`kdpA` is the strongest signal under both. A result that survives a change of
method belongs to the bacteria rather than to the software.

One caveat, stated rather than buried: GEO supplies this series as a file named
"Normalized_counts". Its values are integers, so DESeq2 accepts them, but
DESeq2 is written for raw counts and normalises them itself. The agreement
above should be read with that in mind.

## Running them

```bash
# R
install.packages(c("AMR", "ggplot2", "readxl"))
if (!require("BiocManager")) install.packages("BiocManager")
BiocManager::install(c("limma", "DESeq2"))

# Python
pip install pandas scikit-learn matplotlib biopython openpyxl
```

```bash
Rscript 01_resistance_trends_R/amr_analysis.R
python3 02_resistance_prediction_python/predict_resistance.py
python3 03_sequence_alignment_python/tem_variants.py
Rscript 04_rnaseq_bioconductor/prepare_counts.R   # downloads from GEO first
Rscript 04_rnaseq_bioconductor/bioc_rnaseq.R
Rscript 04_rnaseq_bioconductor/deseq2_rnaseq.R    # the same contrast, second method
python3 05_protein_structure_databases/protein_analysis.py
python3 05_protein_structure_databases/blast_search.py   # queued at NCBI; can be slow
```

## Reading further

[**ANALYSES.md**](ANALYSES.md) takes each of the five in turn — the question,
the method, the result, and an honest reading of what it does and does not
show. The full write-up with figures is
[AMR_Self_Paced_Study_Report.pdf](AMR_Self_Paced_Study_Report.pdf).
