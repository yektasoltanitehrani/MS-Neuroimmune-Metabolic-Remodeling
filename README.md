# Neuroimmune Metabolic Remodeling in Multiple Sclerosis

**Integrative single-nucleus and spatial transcriptomic reanalysis**  
Research portfolio • Exploratory release `v0.1.0`

## Overview

This independent secondary analysis investigates oxidative phosphorylation (OXPHOS) and fatty acid metabolism (FAM) in myeloid cells and astrocytes in subcortical multiple sclerosis (MS) lesions. It combines donor-level pseudobulk expression analysis, pathway enrichment, cell-type interaction modeling, and an exploratory single-donor Visium analysis.

The project uses published, curated data rather than newly collected patient samples. It is an exploratory research portfolio, not a peer-reviewed manuscript or clinical tool.

## Data and workflow

| Component | Scope |
| --- | --- |
| snRNA-seq | GSE279180; 9,239 myeloid and 13,987 astrocyte nuclei |
| Donor-level comparison | 12 shared donors; 6 controls, 4 chronic-active (CA), 2 chronic-inactive (CI); CA vs control is the primary inferential contrast |
| Spatial pilot | GSE279181, GSM8563705 / MS197U; 4,076 Visium spots from one CA lesion |
| Methods | Scanpy/AnnData, edgeR quasi-likelihood, limma-voom, GSEApy, CAMERA, rank-based pathway scores, partial Spearman correlation, Moran's I |

The two CI donors are descriptive, not a powered disease-group comparison. See [data sources](data/README.md) and [methods and limitations](docs/METHODS.md).

## Selected findings

- In matched-gene-universe GSEA, myeloid OXPHOS and FAM showed positive enrichment in CA vs control in both main and donor-exclusion analyses. Astrocyte OXPHOS showed negative enrichment in both; astrocyte FAM was not significant after FDR adjustment.
- Paired cell-type score differences and interaction GSEA suggested a relative myeloid-versus-astrocyte metabolic transcriptional contrast. CAMERA supported the direction nominally but neither target pathway passed FDR correction. Reduced-sample sensitivity tests were not consistently significant.
- Astrocyte AS_Homeo subtype GSEA showed negative enrichment of both metabolic pathways; donor-score sensitivity results were weaker. Subtype composition and expression estimates remain exploratory.
- In the MS197U spatial pilot, original OXPHOS and FAM scores were strongly associated with RNA count depth. After depth and tissue-area adjustment, myeloid abundance/proportion had weak negative associations with OXPHOS and astrocyte abundance/proportion had weak positive associations across all three scoring methods. These are spot-level associations, not cell-specific metabolic measurements or validation of the snRNA-seq contrast.

### Matched GSEA summary

| Cell type / pathway | Main NES | Main FDR | Sensitivity NES | Sensitivity FDR |
| --- | ---: | ---: | ---: | ---: |
| Myeloid OXPHOS | 1.715 | 0.0186 | 1.687 | 0.0390 |
| Myeloid FAM | 1.823 | 0.0070 | 1.803 | 0.0187 |
| Astrocyte OXPHOS | -1.660 | 0.0408 | -1.707 | 0.0152 |
| Astrocyte FAM | -1.119 | 0.2989 | -1.181 | 0.2767 |

Reported values are rounded from the original analysis record; the archived result CSVs are the primary numerical reference.

## Selected figures

### Donor-level metabolic contrast
![Paired metabolic delta analysis](figures/Paired_Metabolic_Delta_Analysis.png)

### Astrocyte subtype metabolic scores
![Astrocyte subtype metabolic scores](figures/Astrocyte_Subtype_Metabolic_Scores.png)

### Exploratory spatial landscape
![Spatial cell-type and metabolic landscape](figures/MS197U_Spatial_CellType_Metabolism.png)

## Repository structure

```text
notebooks/      Python analysis records (outputs cleared)
scripts/        Recovered CAMERA code and candidate reconstructed models
docs/           Methods, limitations and reproduction notes
data/           GEO accessions and input layout; no raw data
figures/        Selected original figures
results/        Selected original result tables
requirements.txt
```

## Setup and reproduction status

Python dependencies are listed in `requirements.txt`. The original R environment used R 4.6.2, edgeR 5.0.0 and limma 4.0.0 (recorded session information). See [reproduction notes](docs/REPRODUCIBILITY.md) for the notebook order and required intermediates.

```bash
python -m pip install -r requirements.txt
jupyter lab
```

This release archives the completed results and available code. Some interactive R commands were lost from the bounded session history. Reconstructed model scripts are explicitly labeled and have not been numerically checked against the archived outputs. The repository is not currently a verified one-command reproduction. No multi-donor spatial analysis is claimed.

## Citation and attribution

Original dataset and study: [Cell type mapping reveals tissue niches and interactions in subcortical multiple sclerosis lesions](https://doi.org/10.1038/s41593-024-01796-z), *Nature Neuroscience* (2024 online publication). GEO SuperSeries [GSE279183](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279183). The original authors should be credited for the data, annotations and precomputed spatial estimates. This repository presents an independent reanalysis.
