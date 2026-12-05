# HER2-Enriched Subtype Characterization in ER+/HER2− Breast Cancer

Code for the analysis of whole-genome sequencing, transcriptomic and clinical outcome data to characterize the genomic landscape and clinical relevance of the HER2-enriched (HER2E) subtype in ER+/HER2− breast cancer.

## Repository structure

```
.
├── scripts/
│   ├── 1_clinical/        # Clinical variables, survival analysis, PAM50, OncotypeDX
│   ├── 2_transcriptomic/  # Differential expression, enrichment, UMAP, metagenes
│   ├── 3_genomic/         # Drivers, TMB, mutational signatures, FGFR4
│   ├── 4_CN/              # Copy number processing, profiles, gene-level testing, kataegis
│   ├── src/               # Shared general functions
│   └── LICENSE
├── old_scripts/           # Archived, outdated code (not part of the final analysis)
└── .gitignore
```

Each analysis folder has its own `src/` with the helper functions used by its scripts (`clin_functions.R`, `tscr_functions.R`, `gen_functions.R`, `cn_functions.R`). Scripts are prefixed by module (`clin_`, `tscr_`, `gen_`, `cn_`). `*_ERpHER2p` scripts are the analyses in the ER+/HER2+ comparison.

The analysis is mainly written in R, with one Python script (`scripts/4_CN/CN_wgs.py`).

## Data availability

Patient-level data are not included in this repository due to privacy and data-governance restrictions. *(Add access instructions / accession numbers.)*

## License

See [`scripts/LICENSE`](scripts/LICENSE).
