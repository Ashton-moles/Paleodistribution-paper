# Data dictionary

| File | What it is | Rows | Key columns |
|---|---|---:|---|
| `example_epme_cleaned_binned.RData` | Cleaned, stage-binned occurrence table (object `epme_data`) used by `08`/`09` | 72,961 | `genus`, `phylum`, `stage`, `paleolat`, `paleolng`, motility/diet/vision/life-habit categories |
| `epme_data.csv` | Occurrence table exported from the Paleobiology Database with PBDB fields (`occurrence_no`, `collection_no`, `accepted_rank`, `early_interval`, `lng`, `lat`, `paleolng2`, `paleolat2`, ...) | see file | PBDB download fields |
| `ENM_results_pre_all.csv`, `ENM_results_post.csv` | One row per fitted genus-level MaxEnt model, all six environmental variables | 232 / 175 | `genus`, `X.Training.samples`, `np`, `test_AUC`, `test_TSS`, `<var>.permutation.importance`, `<var>.contribution` |
| `ENM_results_pre_sans_o2.csv`, `..._pre_sans_temp.csv`, `..._post_sans_o2.csv`, `..._post_sans_ph.csv` | Same, with one collinear variable removed (see README, collinearity) | per file | as above |
| `Ao and Eo.csv` | Metabolic-trait table used by the Φ scripts: per-taxon `Ao`, `Eo` with standard errors, `phylum`, collection information | per file | `Genus`, `Species`, `phylum`, `Ao`, `Eo` |

**Environment variables** (from cGENIE end-Permian runs, Hulse et al. 2020; not stored here): temperature (`temp`), dissolved oxygen (`O2`, mol/kg), pH, hydrogen sulfide (`H2S`), sulfate (`SO4`), particulate organic carbon (`POC`), salinity.

**Provenance and caveats**
- Occurrences: Paleobiology Database; download date and query are not recorded in the repo.
- The Φ scripts expect the trait table at `Data/Ao_and_Eo.csv`; the committed file is `Ao and Eo.csv`.
- The source citation and version of the `Ao`/`Eo` values are not yet documented here.
- Model result tables are outputs of `02_models.R` (or the original single script) and are committed so the summary statistics reproduce without Java/MaxEnt.
