# Methods and limitations

## Donor-level snRNA-seq

Published annotations identify myeloid and astrocyte nuclei. Donor identifiers were derived from the first token of `patient_id`. Integer nonnegative count-like expression was checked, and counts were summed per donor and gene. The main comparison used six controls and four CA donors, with CI donors retained for descriptive analyses. edgeR quasi-likelihood models used TMM normalization and robust dispersion estimation. Sensitivity analyses excluded two control donors per cell type, based on the original QC workflow. For paired analyses the union of excluded donors was removed (seven primary donors retained).

Matched-universe Hallmark GSEA used signed negative log10 nominal P values for DE and moderated t statistics for the interaction analysis; 1,000 permutations, weight 1, seed 42, gene set sizes 15–500, one thread. FDR values printed as zero in finite-permutation GSEA are numerical estimates, not literal probabilities of zero. Leading-edge overlap is descriptive and not independent validation. Full-set donor scores used gene-wise z scores of normalized logCPM. Subtype eligibility required at least 30 nuclei per donor and at least three donors per compared group. CAMERA estimated inter-gene correlation on the matched tested genes, with negative correlation disallowed. The interaction design used donor fixed effects, a myeloid indicator and a myeloid-by-CA term; library normalization was performed separately by cell type.

## Spatial pilot

Only MS197U (one CA donor) was analyzed. All 4,076 spots were retained. Supplied broad cell-type abundance and proportion estimates and Hallmark scores were integrated with the spot metadata. Alternative scores used mean log1p expression after library-size normalization to 10,000, and pathway RNA counts as a percentage of total counts. Gene coverage was 200/200 OXPHOS and 146/158 FAM. Partial Spearman correlations were computed by residualizing ranks against ranked total counts and tissue-area indicators, with mitochondrial RNA percentage as a sensitivity covariate. Global Moran's I used binary symmetric first-order hexagonal-grid neighbors (11,922 edges, one connected component) on ranks and adjusted residuals. No spot-level inferential P values were reported.

## Interpretation and limitations

- Small donor sample sizes, imbalanced clinical groups and possible age, RIN, PMI and batch confounding limit population-level inference. No comprehensive clinical covariate adjustment was completed.
- The snRNA-seq GSEA and gene-score analyses measure different summaries; their direction and significance need not agree. The original astrocyte full pathway score did not reproduce a simple negative CA-control mean for OXPHOS despite negative GSEA enrichment.
- CAMERA did not yield FDR-significant target pathways. Donor exclusions weakened several tests; zero FDR estimates from GSEA are not proof of certainty. Neither score nor pathway enrichment measures metabolic flux.
- Cell composition measures are compositional, and abundance estimates are model-derived. Spatial scores represent mixtures of cells. Supplied deconvolution is at broad cell-type level, not individual myeloid/astrocyte subtypes. The spatial pilot is not independent replication and cannot support generalization across patients.
- Original OXPHOS score correlation with total counts was 0.885; RNA-fraction correlation was 0.441. For FAM these values were 0.643 and 0.129. Adjustment strongly reduced metabolic spatial autocorrelation but cannot establish whether the removed variation was technical or biological. Residual spatial dependence and shared expression-derived inputs remain.
- Missing portions of original R session code limit exact reproduction. Candidate reconstruction is provided separately, and archived outputs have not been replaced. The notebooks retain exploratory sections and should not be treated as a fully tested pipeline.
