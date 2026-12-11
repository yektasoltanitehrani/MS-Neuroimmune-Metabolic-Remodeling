# Recovered CAMERA analysis from notebook 06, with standalone input setup.
# Run: Rscript scripts/recovered_camera.R /path/to/MS_Project
# Writes to results/reconstructed/; never overwrites archived results.
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args)) path.expand(args[1]) else getwd()
results_path <- file.path(project, "results")
output_path <- file.path(results_path, "reconstructed")
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
read_table <- function(name) read.csv(file.path(results_path, name), row.names = 1, check.names = FALSE)
mg_counts <- as.matrix(read_table("myeloid_pseudobulk_counts.csv"))
as_counts <- as.matrix(read_table("astrocyte_pseudobulk_counts.csv"))
mg_meta <- read_table("myeloid_pseudobulk_metadata.csv")
as_meta <- read_table("astrocyte_pseudobulk_metadata.csv")
interaction_main <- read_table("CellType_Disease_Interaction_Main.csv")
interaction_sens <- read_table("CellType_Disease_Interaction_Sensitivity.csv")
primary_donors <- rownames(mg_meta)[mg_meta$lesion_type %in% c("Ctrl", "CA")]
stopifnot(all(primary_donors %in% colnames(mg_counts)),
          all(primary_donors %in% colnames(as_counts)),
          all(primary_donors %in% rownames(as_meta)),
          all(as.character(mg_meta[primary_donors, "lesion_type"]) == as.character(as_meta[primary_donors, "lesion_type"])),
          length(primary_donors) == 10L)
interaction_sens_donors <- setdiff(primary_donors, c("CO41", "CO74", "CO85"))
stopifnot(length(interaction_sens_donors) == 7L)

library(edgeR)
library(limma)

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

# Matched gene universe

camera_genes <- intersect(
    rownames(interaction_main),
    rownames(interaction_sens)
)

camera_index <- ids2indices(
    hallmark_sets,
    camera_genes
)

camera_index <- camera_index[
    lengths(camera_index) >= 15 &
    lengths(camera_index) <= 500
]

cat("Common genes:", length(camera_genes), "\n")
cat("Tested pathways:", length(camera_index), "\n")

run_camera <- function(donors, de_result, analysis_name) {

    lesion <- as.character(
        mg_meta[donors, "lesion_type"]
    )

    mg <- DGEList(
        counts = mg_counts[, donors, drop = FALSE]
    )

    ast <- DGEList(
        counts = as_counts[, donors, drop = FALSE]
    )

    mg <- normLibSizes(mg, method = "TMM")
    ast <- normLibSizes(ast, method = "TMM")

    genes <- rownames(de_result)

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

    # Reconstruct voom model

    v <- voom(
        combined_counts,
        design = design,
        lib.size = effective_lib_sizes,
        normalize.method = "none",
        plot = FALSE
    )

    # Restrict to matched genes

    v <- v[camera_genes, ]

    stopifnot(
        identical(
            rownames(v$E),
            camera_genes
        )
    )

    # CAMERA with estimated gene correlation

    cam <- camera(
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

    cat("\nAnalysis:", analysis_name, "\n")
    cat("Donors:", n, "\n")
    cat("Tested pathways:", nrow(cam), "\n")

    cat(
        "Significant pathways:",
        sum(cam$FDR < 0.05),
        "\n"
    )

    print(head(cam, 10))

    cat("\nTarget metabolic pathways:\n")

    targets <- c(
        "Oxidative Phosphorylation",
        "Fatty Acid Metabolism"
    )

    print(
        cam[intersect(targets, rownames(cam)), ],
        digits = 6
    )

    return(cam)
}

# Main analysis

camera_main <- run_camera(
    primary_donors,
    interaction_main,
    "Main"
)

# Sensitivity analysis

camera_sens <- run_camera(
    interaction_sens_donors,
    interaction_sens,
    "Sensitivity"
)