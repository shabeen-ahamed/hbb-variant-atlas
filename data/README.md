# Data Provenance

- **ClinVar `variant_summary.txt.gz`**: Downloaded from `ftp://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz` on **21 December 2026** (`459,755,869` bytes).
- **Filtered table (`hbb_hba_grch38.csv`)**: Stream-filtered on GRCh38 by splitting `GeneSymbol` on `;` to retain all records touching `HBB`, `HBA1`, or `HBA2` (2,756 unique GRCh38 `VariationID`s, including `HbS` VariationID `15333`).
- **gnomAD v4**: Queried via the public GraphQL API (`gnomad_r4`, joint exome + genome counts) on **22 December 2026**.
