
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

results_path <- "results"
output_path <- "reproduced_results"

dir.create(
    output_path,
    recursive = TRUE,
    showWarnings = FALSE
)

# ========================================
# 1. Load input data
# ========================================

mg_counts <- as.matrix(
    read.csv(
        file.path(
            results_path,
            "myeloid_pseudobulk_counts.csv"
        ),
        row.names = 1,
        check.names = FALSE
    )
)

as_counts <- as.matrix(
    read.csv(
        file.path(
            results_path,
            "astrocyte_pseudobulk_counts.csv"
        ),
        row.names = 1,
        check.names = FALSE
    )
)

mg_meta <- read.csv(
    file.path(
        results_path,
        "myeloid_pseudobulk_metadata.csv"
    ),
    row.names = 1
)

as_meta <- read.csv(
    file.path(
        results_path,
        "astrocyte_pseudobulk_metadata.csv"
    ),
    row.names = 1
)

# ========================================
# 2. Input validation
# ========================================

stopifnot(
    !anyDuplicated(rownames(mg_counts)),
    !anyDuplicated(rownames(as_counts)),
    all(is.finite(mg_counts)),
    all(is.finite(as_counts)),
    all(mg_counts >= 0),
    all(as_counts >= 0),
    all(mg_counts == round(mg_counts)),
    all(as_counts == round(as_counts))
)

stopifnot(
    setequal(
        colnames(mg_counts),
        rownames(mg_meta)
    ),
    setequal(
        colnames(as_counts),
        rownames(as_meta)
    ),
    setequal(
        rownames(mg_meta),
        rownames(as_meta)
    )
)

stopifnot(
    all(
        mg_meta$lesion_type ==
        as_meta[rownames(mg_meta), "lesion_type"]
    )
)

# ========================================
# 3. Donor cohort selection
# ========================================

primary_donors <- rownames(mg_meta)[
    mg_meta$lesion_type %in% c("Ctrl", "CA")
]

# Reconstructed QC thresholds.
# These reproduce the original donor cohort,
# but historical thresholds are not confirmed.

sensitivity_donors <- primary_donors[
    mg_meta[primary_donors, "n_nuclei"] >= 100 &
    as_meta[primary_donors, "n_nuclei"] >= 100 &
    mg_meta[primary_donors, "library_size"] >= 500000 &
    as_meta[primary_donors, "library_size"] >= 500000
]

write.csv(
    data.frame(
        Donor = primary_donors,
        Lesion = mg_meta[
            primary_donors, "lesion_type"
        ],
        Sensitivity = primary_donors %in%
            sensitivity_donors
    ),
    file.path(output_path, "Donor_Cohorts.csv"),
    row.names = FALSE
)

# ========================================
# 4. Interaction model
# ========================================

run_interaction <- function(donors, analysis_name) {

    cat("\nANALYSIS:", analysis_name, "\n")

    # Separate TMM normalization

    mg <- DGEList(
        counts = mg_counts[, donors, drop = FALSE]
    )

    ast <- DGEList(
        counts = as_counts[, donors, drop = FALSE]
    )

    mg <- normLibSizes(mg, method = "TMM")
    ast <- normLibSizes(ast, method = "TMM")

    # Independent gene filtering

    genes_mg <- rownames(mg)[
        rowSums(cpm(mg) >= 1) >= 4
    ]

    genes_as <- rownames(ast)[
        rowSums(cpm(ast) >= 1) >= 4
    ]

    genes <- intersect(genes_mg, genes_as)

    combined_counts <- cbind(
        mg$counts[genes, , drop = FALSE],
        ast$counts[genes, , drop = FALSE]
    )

    colnames(combined_counts) <- c(
        paste0("MG_", donors),
        paste0("AS_", donors)
    )

    effective_lib_sizes <- c(
        mg$samples$lib.size *
            mg$samples$norm.factors,

        ast$samples$lib.size *
            ast$samples$norm.factors
    )

    # Paired donor-adjusted design

    n <- length(donors)

    lesion <- as.character(
        mg_meta[donors, "lesion_type"]
    )

    sample_info <- data.frame(
        Donor = factor(rep(donors, 2)),
        Lesion = rep(lesion, 2),
        MG = rep(c(1, 0), each = n)
    )

    sample_info$MG_CA <- sample_info$MG *
        as.numeric(sample_info$Lesion == "CA")

    rownames(sample_info) <- colnames(
        combined_counts
    )

    design <- model.matrix(
        ~ 0 + Donor + MG + MG_CA,
        data = sample_info
    )

    stopifnot(
        qr(design)$rank == ncol(design)
    )

    # limma-voom

    v <- voom(
        combined_counts,
        design = design,
        lib.size = effective_lib_sizes,
        normalize.method = "none",
        plot = FALSE
    )

    fit <- lmFit(v, design)

    fit <- eBayes(
        fit,
        robust = TRUE
    )

    de <- topTable(
        fit,
        coef = "MG_CA",
        number = Inf,
        sort.by = "B",
        adjust.method = "BH"
    )

    # Export independently generated results

    write.csv(
        de,
        file.path(
            output_path,
            paste0(
                "CellType_Disease_Interaction_",
                analysis_name,
                ".csv"
            )
        )
    )

    write.csv(
        design,
        file.path(
            output_path,
            paste0(
                "Design_Matrix_",
                analysis_name,
                ".csv"
            )
        )
    )

    cat("Donors:", length(donors), "\n")
    cat("Genes:", nrow(de), "\n")

    cat(
        "Significant genes:",
        sum(de$adj.P.Val < 0.05),
        "\n"
    )

    return(list(
        de = de,
        voom = v,
        design = design
    ))
}

main_model <- run_interaction(
    primary_donors,
    "Main"
)

sens_model <- run_interaction(
    sensitivity_donors,
    "Sensitivity"
)

# ========================================
# 5. Hallmark gene sets
# ========================================

gmt <- strsplit(
    readLines(
        file.path(
            results_path,
            "Hallmark_2020_CAMERA.gmt"
        )
    ),
    "\t",
    fixed = TRUE
)

hallmark_sets <- lapply(
    gmt,
    function(x) unique(x[-c(1, 2)])
)

names(hallmark_sets) <- vapply(
    gmt,
    function(x) x[1],
    character(1)
)

camera_genes <- intersect(
    rownames(main_model$de),
    rownames(sens_model$de)
)

camera_index <- ids2indices(
    hallmark_sets,
    camera_genes
)

camera_index <- camera_index[
    lengths(camera_index) >= 15 &
    lengths(camera_index) <= 500
]

cat("\nCAMERA common genes:",
    length(camera_genes), "\n")

cat("CAMERA pathways:",
    length(camera_index), "\n")

# ========================================
# 6. CAMERA pathway analysis
# ========================================

run_camera <- function(model, analysis_name) {

    v <- model$voom[camera_genes, ]

    stopifnot(
        identical(
            rownames(v$E),
            camera_genes
        )
    )

    cam <- camera(
        v,
        index = camera_index,
        design = model$design,
        contrast = match(
            "MG_CA",
            colnames(model$design)
        ),
        inter.gene.cor = NA,
        allow.neg.cor = FALSE,
        sort = TRUE
    )

    write.csv(
        cam,
        file.path(
            output_path,
            paste0(
                "Interaction_CAMERA_",
                analysis_name,
                ".csv"
            )
        )
    )

    cat("\nCAMERA:", analysis_name, "\n")
    cat("Pathways:", nrow(cam), "\n")

    cat(
        "Significant pathways:",
        sum(cam$FDR < 0.05),
        "\n"
    )

    return(cam)
}

camera_main <- run_camera(
    main_model,
    "Main"
)

camera_sens <- run_camera(
    sens_model,
    "Sensitivity"
)

# ========================================
# 7. Record software environment
# ========================================

writeLines(
    capture.output(sessionInfo()),
    file.path(output_path, "R_SessionInfo.txt")
)

cat("\nPIPELINE COMPLETED SUCCESSFULLY\n")
