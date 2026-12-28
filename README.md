# Haemoglobinopathy Variant Atlas (`HBB`, `HBA1`, `HBA2`)

Independent computational project using **public databases only**.  
*This is not a clinical test, not wet-lab genotyping, and not medical advice.*

## Overview
This repository builds a reproducible variant atlas for the three primary human globin genes (**HBB**, **HBA1**, and **HBA2**) by combining clinical variant classifications from **ClinVar** with population allele frequencies from **gnomAD v4**, alongside a supervised machine-learning baseline evaluating the limits of sequence-only pathogenicity prediction.

- **ClinVar source:** `variant_summary.txt.gz` downloaded on **21 December 2026** (`459,755,869` bytes).
- **gnomAD source:** GraphQL API (`dataset: gnomad_r4`, joint exome + genome `AC/AN`) queried on **22 December 2026**.
- **Filter rule:** `GeneSymbol` is split on `;` before set intersection so multi-gene records such as **HbS** (`VariationID 15333`, `HBB;LOC106099062;LOC107133510`) are retained.

## Main Results
- **ClinVar Catalogue (GRCh38):** Retained **2,756** unique GRCh38 variants (**1,876** *HBB*, **468** *HBA1*, **435** *HBA2*), including **440** *HBB*, **155** *HBA1*, and **190** *HBA2* variants in the Pathogenic / Likely pathogenic (`P/LP`) family.
- **gnomAD v4 Frequencies:** In the gnomAD South Asian (`SAS`) group, **IVS-I-5 G>C** (`0.4855%`) and **HbE** (`0.2580%`) are enriched relative to other ancestry groups, whereas **HbS** (`0.0890%` in `SAS` vs `4.9487%` in `AFR`) highlights the ascertainment limits of global reference cohorts.
- **Machine Learning Baseline:** Random Forest and Logistic Regression classifiers trained on basic variant features (gene, consequence type, cDNA position) across 1,724 clear ClinVar variants achieved **89.4%** and **90.0%** test accuracy respectively (vs. `55.6%` majority baseline). However, when restricted to **missense variants only** (249 variants), Random Forest accuracy dropped to **80.0%** (**66.3%** balanced accuracy vs. `77.3%` majority baseline), demonstrating that simple sequence features cannot reliably separate harmful from benign missense substitutions.

## Figures
### 1. ClinVar Classification Breakdown
![ClinVar classification counts](results/figures/hb_class_bars.png)

### 2. gnomAD v4 Ancestry Allele Frequencies
![gnomAD allele frequencies](results/figures/hb_af_bars.png)

### 3. HBB Protein Lollipop Plot (`P/LP` Missense)
![HBB lollipop plot](results/figures/hb_lollipop.png)

### 4. Machine Learning Confusion Matrix
![ML confusion matrix](results/figures/ml_confusion.png)

## Limits, in One Breath
gnomAD South Asian (`SAS`) frequencies describe a reference cohort label, not a representative population survey of India, and short-read SNV queries do not capture large alpha-globin structural deletions (`-α3.7`, `-α4.2`). See [`writeup/short_note.md`](writeup/short_note.md) for the full analysis.

## How to run

All commands are run from the repository root. The committed tables and figures can be regenerated with the steps below.

1. Create an environment and install the pinned Python packages:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

2. Download the official NCBI ClinVar release into the `data/` folder. `scripts/01_filter_clinvar.py` reads `data/variant_summary.txt.gz`, and that large file is not stored in the repository (it is listed in `.gitignore`):

```bash
cd data
curl -O https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz
cd ..
```

ClinVar is updated regularly, so a newer download can give slightly different counts from the 21 December 2026 snapshot described above.

3. Run the scripts in order:

```bash
python scripts/01_filter_clinvar.py   # writes data/hbb_hba_grch38.csv
python scripts/02_query_gnomad.py     # queries the gnomAD v4 API; writes results/tables/gnomad_raw.json and gnomad_af_table.csv
python scripts/03_plots.py            # writes the ClinVar, gnomAD and HBB lollipop figures
python scripts/04_ml_baseline.py      # writes the ML baseline metrics and confusion matrix
```

The plotting and machine-learning scripts only need the committed `data/hbb_hba_grch38.csv` and `results/tables/gnomad_af_table.csv`, so the figures can also be redrawn without downloading ClinVar again.

## Repository Structure
```text
├── LICENSE                       # MIT license
├── README.md                     # This overview
├── requirements.txt              # Pinned Python packages
├── data/
│   ├── README.md                 # Exact download dates and byte sizes
│   └── hbb_hba_grch38.csv        # Filtered GRCh38 ClinVar table (2,756 rows)
├── scripts/
│   ├── 01_filter_clinvar.py      # Stream-filter ClinVar gzip without full extraction
│   ├── 02_query_gnomad.py        # Batched GraphQL query to gnomAD v4
│   ├── 03_plots.py               # Generates ClinVar, gnomAD, and HBB lollipop figures
│   └── 04_ml_baseline.py         # Supervised ML classification & missense-only test
├── results/
│   ├── figures/                  # High-resolution PNG plots
│   └── tables/                   # Raw gnomAD JSON and tidy AF CSV table
└── writeup/
    └── short_note.md             # India screening context and methodological limits
```
