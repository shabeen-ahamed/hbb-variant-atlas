# A public-database atlas of HBB, HBA1 and HBA2 variants, with a careful look at alleles relevant to India

> **Disclaimer:** This is an independent computational project using public databases only. It is not a clinical test, not wet-lab genotyping, and not medical advice.

## 1. Why These Three Genes
Adult human haemoglobin (a2b2) relies on alpha-globin chains encoded by **HBA1** and **HBA2** (chromosome 16) and beta-globin chains encoded by **HBB** (chromosome 11). Single-nucleotide changes and deletions in these three genes underlie sickle cell disease and alpha- or beta-thalassaemia, which represent major public-health priorities across India.

## 2. Methods
- **ClinVar Catalogue:** Stream-filtered `variant_summary.txt.gz` (downloaded 21 December 2026; 459,755,869 bytes) without unzipping the full archive. Multi-gene entries in `GeneSymbol` were split on `;` before intersecting with `{HBB, HBA1, HBA2}` so multi-locus entries such as HbS (`HBB;LOC106099062;LOC107133510`, VariationID `15333`) were preserved. Records were deduplicated by `VariationID` preferring `GRCh38` and grouped into clean clinical significance buckets.
- **gnomAD v4 Population Frequencies:** Queried the public gnomAD GraphQL API (`dataset: gnomad_r4`) in a single batched request for **HbS** (`11-5227002-T-A`), **HbE** (`11-5226943-C-T`), and **IVS-I-5 G>C** (`11-5226925-C-G`), computing joint allele frequency as `AC / AN` across six ancestry groups (`AFR`, `SAS`, `EAS`, `AMR`, `MID`, `NFE`).

## 3. Catalogue & Frequency Results
- **ClinVar GRCh38 Counts:** Retained **2,756** unique GRCh38 variants: **1,876** in *HBB* (440 Pathogenic/Likely pathogenic), **468** in *HBA1* (155 P/LP), and **435** in *HBA2* (190 P/LP).
- **gnomAD v4 Joint Frequencies:**
  - **IVS-I-5 G>C (`c.92+5G>C`, rs33915217):** Enriched in the gnomAD South Asian (`SAS`) group at **0.4855%** (442 / 91,042 alleles; 2 homozygotes), compared to 0.0040% in `AFR` and 0.0001% in `NFE`.
  - **HbE (`c.79G>A`, rs33950507):** Highest in the gnomAD `SAS` group at **0.2580%** (235 / 91,080 alleles; 4 homozygotes), followed by East Asian (`EAS`) at **0.0847%**.
  - **HbS (`c.20A>T`, rs334):** Highest in the gnomAD African (`AFR`) group at **4.9487%** (3,707 / 74,908 alleles; 36 homozygotes), versus **0.0890%** in `SAS` (81 / 91,040 alleles).

## 4. Crucial Limits: What These Numbers Do Not Say
1. **gnomAD `SAS` is not a representative survey of India:** The South Asian ancestry label in gnomAD aggregates specific research cohorts and does not systematically sample India's tribal belts, Deccan plateau pockets, or island communities where sickle cell trait and disease are concentrated. A low `SAS` frequency for HbS in gnomAD (`0.0890%`) is **not** evidence that HbS is rare in India; national and state screening programmes provide the true epidemiological map.
2. **Alpha-thalassaemia deletions are poorly captured:** Common Indian alpha-thalassaemia alleles are large structural deletions (`-a3.7`, `-a4.2`, `--SEA`) rather than single-nucleotide variants. Short-read SNV queries in gnomAD do not capture these copy-number losses.
3. **Quality flags & ClinVar bias:** Both HbS and HbE carried a `discrepant_frequencies` filter flag in gnomAD v4 (indicating differences between exome and genome callsets), and ClinVar counts reflect laboratory submissions rather than population prevalence.

## 5. Takeaway for Screening Contexts
Public variant atlases confirm the prominence of splice-site (beta-thalassaemia `IVS-I-5 G>C`) and structural (`HbE`) alleles in South Asian reference sets, while underscoring why targeted local screening programmes remain indispensable for sickle cell (`HbS`) and deletion-driven alpha-thalassaemia across diverse Indian regions.
