# Data sources

This independent reanalysis uses publicly released, processed human brain transcriptomic data from the study [Cell type mapping reveals tissue niches and interactions in subcortical multiple sclerosis lesions](https://doi.org/10.1038/s41593-024-01796-z). The original study authors created the cell annotations, spatial deconvolution estimates and supplied pathway scores.

- [GSE279180: snRNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279180): `GSE279180_ctype_MG.h5ad` and `GSE279180_ctype_AS.h5ad`.
- [GSE279181: spatial transcriptomics](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279181): pilot [GSM8563705](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8563705), `GSM8563705_visium_MS197U.h5ad`.
- [GSE279183: SuperSeries](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279183).

Place the files as follows (not bundled):

```text
data/
  GSE279180_ctype_MG.h5ad
  GSE279180_ctype_AS.h5ad
  spatial/GSM8563705_visium_MS197U.h5ad
```

Data should be downloaded from GEO, subject to the original data-use terms. Do not commit raw data, donor metadata, or patient-level intermediates. Hallmark gene sets were obtained through GSEApy using `MSigDB_Hallmark_2020`; consult the relevant terms before redistribution. No other Visium samples are needed to view the completed pilot results.
