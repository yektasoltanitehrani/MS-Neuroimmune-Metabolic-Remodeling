
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

pb_dir <- "external_validation/pseudobulk"
out_dir <- "external_validation/results"

dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

cat("TMM NORMALIZATION AND GENE FILTERING\n")
cat("========================================\n")

# --------------------------------------------------
# 1. Load discovery cohort
# --------------------------------------------------

discovery_main <- read.csv(
    "results/CellType_Disease_Interaction_Main.csv",
    row.names = 1
)

discovery_sens <- read.csv(
    "results/CellType_Disease_Interaction_Sensitivity.csv",
    row.names = 1
)

discovery_common <- intersect(
    rownames(discovery_main),
    rownames(discovery_sens)
)

# --------------------------------------------------
# 2. Load pathway gene sets
# --------------------------------------------------

gmt <- strsplit(
    readLines("results/Hallmark_2020_CAMERA.gmt"),
    "\t",
    fixed = TRUE
)

hallmark <- lapply(
    gmt,
    function(x) unique(x[-c(1, 2)])
)

names(hallmark) <- vapply(
    gmt,
    function(x) x[1],
    character(1)
)

ox_name <- grep(
    "OXIDATIVE[ _]PHOSPHORYLATION",
    names(hallmark),
    ignore.case = TRUE,
    value = TRUE
)

fam_name <- grep(
    "FATTY[ _]ACID[ _]METABOLISM",
    names(hallmark),
    ignore.case = TRUE,
    value = TRUE
)

stopifnot(
    length(ox_name) == 1,
    length(fam_name) == 1
)

targets <- list(
    OXPHOS = hallmark[[ox_name]],
    FAM = hallmark[[fam_name]],
    Core_8_Genes = c(
        "ACADSB",
        "ACAT1",
        "ATP5F1D",
        "ATP5MC3",
        "COX15",
        "COX4I1",
        "MDH1",
        "SLC25A6"
    )
)

# --------------------------------------------------
# 3. Normalization function
# --------------------------------------------------

run_normalization <- function(analysis_name) {

    cat("\n========================================\n")
    cat("ANALYSIS:", analysis_name, "\n")
    cat("========================================\n")

    mg_counts <- as.matrix(
        read.csv(
            file.path(
                pb_dir,
                paste0(
                    "GSE180759_MG_",
                    analysis_name,
                    "_Counts.csv"
                )
            ),
            row.names = 1,
            check.names = FALSE
        )
    )

    as_counts <- as.matrix(
        read.csv(
            file.path(
                pb_dir,
                paste0(
                    "GSE180759_AS_",
                    analysis_name,
                    "_Counts.csv"
                )
            ),
            row.names = 1,
            check.names = FALSE
        )
    )

    stopifnot(
        identical(
            colnames(mg_counts),
            colnames(as_counts)
        ),
        all(is.finite(mg_counts)),
        all(is.finite(as_counts)),
        all(mg_counts >= 0),
        all(as_counts >= 0),
        all(mg_counts == floor(mg_counts)),
        all(as_counts == floor(as_counts))
    )

    # Create edgeR objects

    mg <- DGEList(counts = mg_counts)
    ast <- DGEList(counts = as_counts)

    # Separate TMM normalization

    mg <- normLibSizes(
        mg,
        method = "TMM"
    )

    ast <- normLibSizes(
        ast,
        method = "TMM"
    )

    mg$samples$effective_library_size <-
        mg$samples$lib.size *
        mg$samples$norm.factors

    ast$samples$effective_library_size <-
        ast$samples$lib.size *
        ast$samples$norm.factors

    cat("\nMG NORMALIZATION FACTORS\n")
    print(mg$samples)

    cat("\nAS NORMALIZATION FACTORS\n")
    print(ast$samples)

    # ----------------------------------------------
    # 4. CPM filtering
    # ----------------------------------------------

    mg_cpm <- cpm(mg)
    as_cpm <- cpm(ast)

    min_cpm <- 1
    min_donors <- 4

    mg_keep <- rownames(mg_cpm)[
        rowSums(mg_cpm >= min_cpm) >= min_donors
    ]

    as_keep <- rownames(as_cpm)[
        rowSums(as_cpm >= min_cpm) >= min_donors
    ]

    common_genes <- intersect(
        mg_keep,
        as_keep
    )

    cross_cohort_genes <- intersect(
        common_genes,
        discovery_common
    )

    cat("\nGENE FILTERING SUMMARY\n")

    cat(
        "Donors:",
        ncol(mg_counts), "\n"
    )

    cat(
        "Original genes:",
        nrow(mg_counts), "\n"
    )

    cat(
        "Retained MG genes:",
        length(mg_keep), "\n"
    )

    cat(
        "Retained AS genes:",
        length(as_keep), "\n"
    )

    cat(
        "Shared retained genes:",
        length(common_genes), "\n"
    )

    cat(
        "Overlap with discovery common:",
        length(cross_cohort_genes), "\n"
    )

    # ----------------------------------------------
    # 5. Final pathway coverage
    # ----------------------------------------------

    coverage <- do.call(
        rbind,
        lapply(names(targets), function(name) {

            genes <- targets[[name]]

            retained <- intersect(
                genes,
                common_genes
            )

            shared <- intersect(
                genes,
                cross_cohort_genes
            )

            data.frame(
                Analysis = analysis_name,
                Pathway = name,
                Total_genes = length(genes),
                Retained_genes = length(retained),
                Cross_cohort_genes = length(shared),
                Coverage_percent = round(
                    100 * length(retained) /
                    length(genes),
                    2
                )
            )
        })
    )

    cat("\nPOST-FILTERING PATHWAY COVERAGE\n")

    print(
        coverage,
        row.names = FALSE
    )

    cat("\nCORE GENE RETENTION\n")

    core_status <- data.frame(
        Gene = targets$Core_8_Genes,
        MG_retained =
            targets$Core_8_Genes %in% mg_keep,
        AS_retained =
            targets$Core_8_Genes %in% as_keep,
        Both_retained =
            targets$Core_8_Genes %in% common_genes
    )

    print(
        core_status,
        row.names = FALSE
    )

    # ----------------------------------------------
    # 6. Save results
    # ----------------------------------------------

    write.csv(
        mg$samples,
        file.path(
            out_dir,
            paste0(
                "MG_TMM_",
                analysis_name,
                ".csv"
            )
        )
    )

    write.csv(
        ast$samples,
        file.path(
            out_dir,
            paste0(
                "AS_TMM_",
                analysis_name,
                ".csv"
            )
        )
    )

    write.csv(
        data.frame(Gene = common_genes),
        file.path(
            out_dir,
            paste0(
                "Filtered_Genes_",
                analysis_name,
                ".csv"
            )
        ),
        row.names = FALSE
    )

    write.csv(
        core_status,
        file.path(
            out_dir,
            paste0(
                "Core_Gene_Retention_",
                analysis_name,
                ".csv"
            )
        ),
        row.names = FALSE
    )

    return(coverage)
}

# --------------------------------------------------
# 7. Run all configurations
# --------------------------------------------------

main_coverage <- run_normalization(
    "Main"
)

qc_coverage <- run_normalization(
    "Sensitivity_QC"
)

donor_coverage <- run_normalization(
    "Sensitivity_Donors"
)

final_coverage <- rbind(
    main_coverage,
    qc_coverage,
    donor_coverage
)

cat("\nFINAL COVERAGE SUMMARY\n")
cat("========================================\n")

print(
    final_coverage,
    row.names = FALSE
)

write.csv(
    final_coverage,
    file.path(
        out_dir,
        "Post_Filtering_Pathway_Coverage.csv"
    ),
    row.names = FALSE
)

cat("\nTMM NORMALIZATION COMPLETED\n")
