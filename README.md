# Neuroimmune Metabolic Remodeling in Multiple Sclerosis

## Integrative Transcriptomics, Explainable Machine Learning,
## Systems Biology and Molecular Docking

**Researcher:** Yekta Soltani Tehrani

**Project status:** Computational development completed;
manuscript in preparation.

## Project Overview

This computational research project investigates
cell-type-dependent metabolic transcriptional remodeling
in multiple sclerosis, with a particular focus on
myeloid cells and astrocytes.

The project integrates single-nucleus RNA sequencing,
spatial transcriptomics, interpretable machine learning,
protein interaction networks, pharmacological evidence,
and exploratory molecular docking.

## Research Objectives

- Investigate differential metabolic responses between
  myeloid cells and astrocytes.
- Evaluate oxidative phosphorylation and fatty acid metabolism.
- Examine reproducibility across independent datasets.
- Explore interpretable donor-level machine learning.
- Integrate complementary biological evidence.
- Prioritize molecular candidates for future investigation.
- Explore the structural tractability of selected candidates.

## Research Workflow

| Phase | Research Component |
|---|---|
| 0 | Computational reproducibility |
| 1 | Independent cohort evaluation |
| 2 | Machine learning and explainable AI |
| 3 | Network and systems biology |
| 4 | Spatial transcriptomics and evidence integration |
| 5 | Therapeutic target exploration |
| 6 | Molecular docking and structural bioinformatics |
| 7 | Final scientific integration |

## Datasets

- GSE279180: discovery transcriptomic and spatial analyses.
- GSE180759: independent transcriptomic cohort evaluation.

Public datasets are available through the NCBI Gene
Expression Omnibus.

- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279180
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180759

## Selected Quantitative Results

| Research Metric | Result |
|---|---:|
| Genes tested in the primary interaction analysis | 13,529 |
| FDR-significant interaction genes | 37 |
| Metabolic candidate genes | 8 |
| External directional agreement | 6/8 |
| Frozen models evaluated externally | 9 |
| Exact permutation model fits | 12,600 |
| Core8 external ROC-AUC | 0.833 |
| FAM external accuracy | 85.7% |
| Spatial transcriptomic spots | 16,581 |
| Integrated evidence columns | 158 |
| Alternative weighting simulations | 10,000 |
| Bioactivity records screened | 416 |
| Candidate compounds docked | 7 |
| Predicted docking poses | 58 |
| Reference redocking RMSD | 0.622 angstroms |

## Metabolic Candidate Genes

ACADSB, ACAT1, ATP5F1D, ATP5MC3, COX15,
COX4I1, MDH1 and SLC25A6.

Integrated evidence prioritization identified COX4I1,
ACAT1, ATP5F1D and MDH1 as the four highest-ranked
candidates under the selected scoring framework.

These rankings do not establish therapeutic efficacy.

## Selected Scientific Results

### Metabolic Pathway Enrichment

![Pathway enrichment](figures/extended_analysis/Figure_01_Metabolic_Pathway_Enrichment.png)

### Donor-Level Metabolic Remodeling

![Donor analysis](figures/extended_analysis/Figure_02_Donor_Metabolic_Remodeling.png)

### External Machine Learning Evaluation

![Machine learning](figures/extended_analysis/Figure_03_External_ML_Performance.png)

### Explainable Machine Learning

![Explainable AI](figures/extended_analysis/XAI_Core8_Coefficients.png)

### Integrated Candidate Prioritization

![Candidate prioritization](figures/extended_analysis/Figure_04_Candidate_Prioritization.png)

### Spatial Transcriptomics

![Spatial sensitivity](figures/extended_analysis/Figure_05_Spatial_QC_Sensitivity.png)

### Molecular Docking and Structural Bioinformatics

Exploratory MDH1 docking used the experimental
protein structure PDB 7RM9.

![MDH1 structural visualization](figures/extended_analysis/CHEMBL4068781_Publication_Pocket.png)

![Additional structural visualization](figures/extended_analysis/CHEMBL4074694_Publication_Pocket.png)

![Docking and bioactivity](figures/extended_analysis/Figure_06_Docking_Bioactivity_Revised.png)

## Computational Methods and Tools

### Transcriptomics and Statistics

- Python and R
- Scanpy and AnnData
- Donor-level pseudobulk analysis
- edgeR and limma-voom
- Differential expression and interaction modeling
- GSEA and CAMERA
- Multiple-testing correction

### Machine Learning and Explainable AI

- Scikit-learn
- Regularized logistic regression
- Leave-one-donor-out cross-validation
- Exact permutation testing
- External model evaluation
- Additive feature contribution analysis

### Systems Biology and Spatial Transcriptomics

- STRING and IntAct
- NetworkX
- Functional enrichment
- Spatial autocorrelation
- Spatial block bootstrap
- Multi-criteria decision analysis

### Drug Discovery and Structural Bioinformatics

- ChEMBL and Open Targets
- Protein Data Bank
- RDKit
- PDBFixer and OpenMM
- Meeko and AutoDock Vina
- Reference ligand redocking
- PyMOL

## Repository Structure

| Directory | Contents |
|---|---|
| notebooks/ | Sixteen research notebooks |
| scripts/ | Selected Python, R and PyMOL scripts |
| config/ | Project configuration |
| environment/ | Software environment specifications |
| docs/ | Workflow and setup documentation |
| figures/ | Selected scientific figures |
| results/ | Previously released research outputs |
| data/ | Existing data-related resources |

## Reproducibility

Selected discovery analyses passed 26 recorded
computational reproduction checks.

The repository contains cleaned notebooks and
selected source scripts.

See:

- [Analysis workflow](docs/Analysis_Workflow.md)
- [Environment setup](docs/Environment_Setup.md)
- [Path configuration](docs/Path_Configuration.md)

The complete workflow has not yet been independently
executed end-to-end in a clean environment.

Some analyses require external datasets, additional
generated intermediates and separate software environments.

## Scientific Limitations

- External replication was partial and directional.
- The independent transcriptomic cohort contained seven donors.
- Machine learning results remain exploratory because of
  small sample sizes, retrospective feature selection
  and unresolved technical confounding.
- The spatial analysis contained only one MS sample.
- Transcriptomic changes do not directly establish
  metabolic activity.
- Candidate rankings do not establish causal mechanisms
  or validated therapeutic targets.
- Docking scores did not significantly reproduce
  experimental inhibitory potency rankings.
- Clinical diagnostic utility and therapeutic efficacy
  have not been established.

## Manuscript

Cell-Type-Dependent Metabolic Remodeling in Multiple
Sclerosis: Integrative Transcriptomic Analysis,
Explainable Machine Learning, and Structure-Based
Exploration of Candidate Targets.

Status: Manuscript in preparation.

## Research Transparency

This project was developed using an AI-assisted
computational research workflow.

The repository documents applied methods and
computational outputs rather than certification
of independent proficiency.

The findings are exploratory research results
and are not clinical recommendations.
