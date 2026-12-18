
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

pb_dir <- "external_validation/pseudobulk"
out_dir <- "external_validation/results"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

analyses <- c(
    "Main",
    "Sensitivity_QC",
    "Sensitivity_Donors"
)

core_genes <- c(
    "ACADSB", "ACAT1", "ATP5F1D",
    "ATP5MC3", "COX15", "COX4I1",
    "MDH1", "SLC25A6"
)

run_interaction <- function(analysis_name) {

    cat("\n========================================\n")
    cat("ANALYSIS:", analysis_name, "\n")
    cat("========================================\n")

    mg_counts <- as.matrix(read.csv(
        file.path(pb_dir, paste0(
            "GSE180759_MG_", analysis_name, "_Counts.csv"
        )),
        row.names = 1,
        check.names = FALSE
    ))

    as_counts <- as.matrix(read.csv(
        file.path(pb_dir, paste0(
            "GSE180759_AS_", analysis_name, "_Counts.csv"
        )),
        row.names = 1,
        check.names = FALSE
    ))

    mg_meta <- read.csv(
        file.path(pb_dir, paste0(
            "GSE180759_MG_", analysis_name, "_Metadata.csv"
        )),
        row.names = 1
    )

    as_meta <- read.csv(
        file.path(pb_dir, paste0(
            "GSE180759_AS_", analysis_name, "_Metadata.csv"
        )),
        row.names = 1
    )

    donors <- colnames(mg_counts)

    stopifnot(
        setequal(donors, colnames(as_counts)),
        all(donors %in% rownames(mg_meta)),
        all(donors %in% rownames(as_meta))
    )

    as_counts <- as_counts[, donors, drop = FALSE]

    lesion <- as.character(
        mg_meta[donors, "lesion_type"]
    )

    stopifnot(
        all(lesion %in% c("Ctrl", "CA")),
        identical(
            lesion,
            as.character(as_meta[donors, "lesion_type"])
        )
    )

    mg <- DGEList(counts = mg_counts)
    ast <- DGEList(counts = as_counts)

    mg <- normLibSizes(mg, method = "TMM")
    ast <- normLibSizes(ast, method = "TMM")

    # CPM-based filtering

    genes_mg <- rownames(mg)[
        rowSums(cpm(mg) >= 1) >= 4
    ]

    genes_as <- rownames(ast)[
        rowSums(cpm(ast) >= 1) >= 4
    ]

    genes <- intersect(genes_mg, genes_as)

    stopifnot(length(genes) > 0)

    combined_counts <- cbind(
        mg$counts[genes, , drop = FALSE],
        ast$counts[genes, , drop = FALSE]
    )

    colnames(combined_counts) <- c(
        paste0("MG_", donors),
        paste0("AS_", donors)
    )

    effective_lib_sizes <- c(
        mg$samples$lib.size * mg$samples$norm.factors,
        ast$samples$lib.size * ast$samples$norm.factors
    )

    n <- length(donors)

    sample_info <- data.frame(
        Donor = factor(rep(donors, 2)),
        Lesion = rep(lesion, 2),
        MG = rep(c(1, 0), each = n)
    )

    sample_info$MG_CA <- (
        sample_info$MG *
        as.numeric(sample_info$Lesion == "CA")
    )

    rownames(sample_info) <- colnames(combined_counts)

    design <- model.matrix(
        ~ 0 + Donor + MG + MG_CA,
        data = sample_info
    )

    stopifnot(
        qr(design)$rank == ncol(design),
        nrow(design) > ncol(design)
    )

    cat("\nMODEL INFORMATION\n")
    cat("Donors:", n, "\n")
    cat("Control donors:", sum(lesion == "Ctrl"), "\n")
    cat("CA donors:", sum(lesion == "CA"), "\n")
    cat("Samples:", nrow(design), "\n")
    cat("Retained genes:", length(genes), "\n")
    cat("Design rank:", qr(design)$rank, "\n")
    cat("Residual DF:",
        nrow(design) - qr(design)$rank, "\n")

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
        sort.by = "B"
    )

    cat("\nDIFFERENTIAL EXPRESSION SUMMARY\n")

    cat("Tested genes:", nrow(de), "\n")

    cat("Nominal P < 0.05:",
        sum(de$P.Value < 0.05), "\n")

    cat("FDR < 0.05:",
        sum(de$adj.P.Val < 0.05), "\n")

    cat("Positive interaction:",
        sum(de$logFC > 0), "\n")

    cat("Negative interaction:",
        sum(de$logFC < 0), "\n")

    cat("\nTOP 10 INTERACTION GENES\n")
    print(head(de, 10))

    core_result <- de[
        intersect(core_genes, rownames(de)),
        ,
        drop = FALSE
    ]

    cat("\nCORE 8 GENES\n")
    print(core_result)

    write.csv(
        de,
        file.path(out_dir, paste0(
            "GSE180759_Interaction_", analysis_name, ".csv"
        ))
    )

    write.csv(
        core_result,
        file.path(out_dir, paste0(
            "GSE180759_Core8_", analysis_name, ".csv"
        ))
    )

    write.csv(
        design,
        file.path(out_dir, paste0(
            "GSE180759_Design_", analysis_name, ".csv"
        ))
    )

    return(data.frame(
        Analysis = analysis_name,
        Donors = n,
        Control = sum(lesion == "Ctrl"),
        CA = sum(lesion == "CA"),
        Genes = nrow(de),
        Nominal_significant = sum(de$P.Value < 0.05),
        FDR_significant = sum(de$adj.P.Val < 0.05),
        Core_genes = nrow(core_result)
    ))
}

summary_table <- do.call(
    rbind,
    lapply(analyses, run_interaction)
)

cat("\nFINAL INTERACTION SUMMARY\n")
print(summary_table)

write.csv(
    summary_table,
    file.path(out_dir, "GSE180759_Interaction_Summary.csv"),
    row.names = FALSE
)

cat("\nINTERACTION ANALYSIS COMPLETED\n")
