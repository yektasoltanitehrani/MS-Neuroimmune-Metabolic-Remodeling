
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

results_path <- "results"

# Load pseudobulk counts

mg_counts <- as.matrix(
    read.csv(
        file.path(results_path,
                  "myeloid_pseudobulk_counts.csv"),
        row.names = 1,
        check.names = FALSE
    )
)

as_counts <- as.matrix(
    read.csv(
        file.path(results_path,
                  "astrocyte_pseudobulk_counts.csv"),
        row.names = 1,
        check.names = FALSE
    )
)

# Load metadata

mg_meta <- read.csv(
    file.path(results_path,
              "myeloid_pseudobulk_metadata.csv"),
    row.names = 1
)

as_meta <- read.csv(
    file.path(results_path,
              "astrocyte_pseudobulk_metadata.csv"),
    row.names = 1
)

# Reconstruct cohorts

primary_donors <- rownames(mg_meta)[
    mg_meta$lesion_type %in% c("Ctrl", "CA")
]

sensitivity_donors <- primary_donors[
    mg_meta[primary_donors, "n_nuclei"] >= 100 &
    as_meta[primary_donors, "n_nuclei"] >= 100 &
    mg_meta[primary_donors, "library_size"] >= 500000 &
    as_meta[primary_donors, "library_size"] >= 500000
]

# Reconstruct statistical model

run_interaction <- function(donors, analysis_name) {

    cat("\n========================================\n")
    cat("ANALYSIS:", analysis_name, "\n")
    cat("========================================\n")

    old_result <- read.csv(
        file.path(
            results_path,
            paste0(
                "CellType_Disease_Interaction_",
                analysis_name,
                ".csv"
            )
        ),
        row.names = 1
    )

    



    # Separate TMM normalization

    mg <- DGEList(
        counts = mg_counts[, donors, drop = FALSE]
    )

    ast <- DGEList(
        counts = as_counts[, donors, drop = FALSE]
    )

    mg <- normLibSizes(mg, method = "TMM")
    ast <- normLibSizes(ast, method = "TMM")

    # Independent CPM-based gene filtering

    mg_cpm <- cpm(mg)
    as_cpm <- cpm(ast)

    genes_mg <- rownames(mg_cpm)[
        rowSums(mg_cpm >= 1) >= 4
    ]

    genes_as <- rownames(as_cpm)[
        rowSums(as_cpm >= 1) >= 4
    ]

    genes <- intersect(genes_mg, genes_as)

    cat("\nINDEPENDENT GENE FILTERING\n")

    cat("Retained MG genes:",
        length(genes_mg), "\n")

    cat("Retained AS genes:",
        length(genes_as), "\n")

    cat("Shared retained genes:",
        length(genes), "\n")

    cat("Exact gene-set match:",
        setequal(genes, rownames(old_result)), "\n")

    stopifnot(
        setequal(genes, rownames(old_result))
    )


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

    n <- length(donors)

    lesion <- as.character(
        mg_meta[donors, "lesion_type"]
    )

    sample_info <- data.frame(
        Donor = factor(rep(donors, 2)),
        Lesion = rep(lesion, 2),
        MG = rep(c(1, 0), each = n)
    )

    sample_info$MG_CA <- (
        sample_info$MG *
        as.numeric(sample_info$Lesion == "CA")
    )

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
    fit <- eBayes(fit, robust = TRUE)

    new_result <- topTable(
        fit,
        coef = "MG_CA",
        number = Inf,
        sort.by = "none"
    )

    new_result <- new_result[
        rownames(old_result), ,
        drop = FALSE
    ]

    # Compare with previous results

    cat("Donors:", length(donors), "\n")
    cat("Samples:", ncol(combined_counts), "\n")
    cat("Genes:", nrow(new_result), "\n")
    cat("Design rank:", qr(design)$rank, "\n")
    cat("Residual DF:", nrow(design) -
        qr(design)$rank, "\n")

    cat("\nNUMERICAL COMPARISON\n")

    for (column in c(
        "logFC", "AveExpr", "t",
        "P.Value", "adj.P.Val", "B"
    )) {

        old <- old_result[[column]]
        new <- new_result[[column]]

        cat("\nMetric:", column, "\n")

        cat(
            "Pearson correlation:",
            cor(old, new),
            "\n"
        )

        cat(
            "Maximum absolute difference:",
            max(abs(old - new)),
            "\n"
        )
    }

    cat("\nOld significant genes:",
        sum(old_result$adj.P.Val < 0.05),
        "\n")

    cat("New significant genes:",
        sum(new_result$adj.P.Val < 0.05),
        "\n")

    comparison <- data.frame(
        Gene = rownames(old_result),
        Old_logFC = old_result$logFC,
        New_logFC = new_result$logFC,
        Old_FDR = old_result$adj.P.Val,
        New_FDR = new_result$adj.P.Val
    )

    print(head(comparison, 10))

    invisible(list(
        de = new_result,
        voom = v,
        design = design
    ))
}

main_reconstructed <- run_interaction(
    primary_donors,
    "Main"
)

sens_reconstructed <- run_interaction(
    sensitivity_donors,
    "Sensitivity"
)


# Load Hallmark gene sets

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

# Define matched gene universe

camera_genes <- intersect(
    rownames(main_reconstructed$de),
    rownames(sens_reconstructed$de)
)

camera_index <- ids2indices(
    hallmark_sets,
    camera_genes
)

camera_index <- camera_index[
    lengths(camera_index) >= 15 &
    lengths(camera_index) <= 500
]

cat("\n========================================\n")
cat("CAMERA GENE UNIVERSE\n")
cat("========================================\n")

cat("Common genes:", length(camera_genes), "\n")
cat("Tested pathways:", length(camera_index), "\n")


# Reproduce CAMERA analysis

reproduce_camera <- function(model, analysis_name) {

    cat("\n========================================\n")
    cat("CAMERA ANALYSIS:", analysis_name, "\n")
    cat("========================================\n")

    v <- model$voom[camera_genes, ]
    design <- model$design

    stopifnot(
        identical(
            rownames(v$E),
            camera_genes
        )
    )

    new_camera <- camera(
        v,
        index = camera_index,
        design = design,
        contrast = match(
            "MG_CA",
            colnames(design)
        ),
        inter.gene.cor = NA,
        allow.neg.cor = FALSE,
        sort = TRUE
    )

    # Load previous results for comparison

    old_camera <- read.csv(
        file.path(
            results_path,
            paste0(
                "Interaction_CAMERA_",
                analysis_name,
                ".csv"
            )
        ),
        row.names = 1
    )

    cat(
        "Exact pathway-set match:",
        setequal(
            rownames(old_camera),
            rownames(new_camera)
        ),
        "\n"
    )

    stopifnot(
        setequal(
            rownames(old_camera),
            rownames(new_camera)
        )
    )

    new_camera <- new_camera[
        rownames(old_camera), ,
        drop = FALSE
    ]

    cat("Pathways:", nrow(new_camera), "\n")

    cat(
        "Direction agreement:",
        all(
            as.character(old_camera$Direction) ==
            as.character(new_camera$Direction)
        ),
        "\n"
    )

    cat("\nNUMERICAL COMPARISON\n")

    for (column in c(
        "NGenes",
        "Correlation",
        "PValue",
        "FDR"
    )) {

        old <- old_camera[[column]]
        new <- new_camera[[column]]

        cat("\nMetric:", column, "\n")

        cat(
            "Pearson correlation:",
            cor(old, new),
            "\n"
        )

        cat(
            "Maximum absolute difference:",
            max(abs(old - new)),
            "\n"
        )
    }

    cat(
        "\nOld significant pathways:",
        sum(old_camera$FDR < 0.05),
        "\n"
    )

    cat(
        "New significant pathways:",
        sum(new_camera$FDR < 0.05),
        "\n"
    )

    targets <- c(
        "Oxidative Phosphorylation",
        "Fatty Acid Metabolism"
    )

    cat("\nORIGINAL METABOLIC PATHWAYS\n")

    print(
        old_camera[targets, ],
        digits = 10
    )

    cat("\nREPRODUCED METABOLIC PATHWAYS\n")

    print(
        new_camera[targets, ],
        digits = 10
    )

    invisible(new_camera)
}

camera_main_reconstructed <- reproduce_camera(
    main_reconstructed,
    "Main"
)

camera_sens_reconstructed <- reproduce_camera(
    sens_reconstructed,
    "Sensitivity"
)
