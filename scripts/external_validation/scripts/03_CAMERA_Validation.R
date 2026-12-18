
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

pb_dir <- "external_validation/pseudobulk"
out_dir <- "external_validation/results/CAMERA"

dir.create(
    out_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

analyses <- c(
    "Main",
    "Sensitivity_QC",
    "Sensitivity_Donors"
)

# Load discovery gene universe

discovery_main <- read.csv(
    "results/CellType_Disease_Interaction_Main.csv",
    row.names = 1
)

discovery_sens <- read.csv(
    "results/CellType_Disease_Interaction_Sensitivity.csv",
    row.names = 1
)

common_genes <- intersect(
    rownames(discovery_main),
    rownames(discovery_sens)
)

# Load Hallmark pathways

gmt <- strsplit(
    readLines("results/Hallmark_2020_CAMERA.gmt"),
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

# Construct paired interaction models

build_model <- function(analysis_name) {

    mg_counts <- as.matrix(read.csv(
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
    ))

    as_counts <- as.matrix(read.csv(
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
    ))

    mg_meta <- read.csv(
        file.path(
            pb_dir,
            paste0(
                "GSE180759_MG_",
                analysis_name,
                "_Metadata.csv"
            )
        ),
        colClasses = "character"
    )

    rownames(mg_meta) <- mg_meta$donor_id

    donors <- colnames(mg_counts)

    stopifnot(
        setequal(donors, colnames(as_counts)),
        all(donors %in% rownames(mg_meta))
    )

    as_counts <- as_counts[, donors, drop = FALSE]

    mg <- normLibSizes(
        DGEList(counts = mg_counts),
        method = "TMM"
    )

    ast <- normLibSizes(
        DGEList(counts = as_counts),
        method = "TMM"
    )

    # Same expression filtering rule

    mg_genes <- rownames(mg)[
        rowSums(cpm(mg) >= 1) >= 4
    ]

    as_genes <- rownames(ast)[
        rowSums(cpm(ast) >= 1) >= 4
    ]

    genes <- intersect(mg_genes, as_genes)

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

    lesion <- mg_meta[donors, "lesion_type"]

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

    v <- voom(
        combined_counts,
        design = design,
        lib.size = effective_lib_sizes,
        normalize.method = "none",
        plot = FALSE
    )

    return(list(
        v = v,
        design = design,
        genes = genes,
        donors = donors
    ))
}

# Build all three models

models <- lapply(analyses, build_model)
names(models) <- analyses

# Fixed cross-cohort gene universe

camera_genes <- Reduce(
    intersect,
    c(
        list(common_genes),
        lapply(models, function(x) x$genes)
    )
)

camera_index <- ids2indices(
    hallmark_sets,
    camera_genes
)

camera_index <- camera_index[
    lengths(camera_index) >= 15 &
    lengths(camera_index) <= 500
]

cat("CAMERA PATHWAY VALIDATION\n")
cat("============================\n")

cat("Common genes:", length(camera_genes), "\n")
cat("Eligible pathways:", length(camera_index), "\n")

stopifnot(length(camera_genes) == 10076)

target_names <- grep(
    "oxidative.phosphorylation|fatty.acid.metabolism",
    names(camera_index),
    ignore.case = TRUE,
    value = TRUE
)

stopifnot(length(target_names) == 2)

summary_list <- list()

# Run CAMERA

for (analysis_name in analyses) {

    model <- models[[analysis_name]]

    v <- model$v[camera_genes, ]

    stopifnot(
        identical(rownames(v$E), camera_genes)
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
            out_dir,
            paste0("CAMERA_", analysis_name, ".csv")
        )
    )

    targets <- cam[
        intersect(target_names, rownames(cam)),
        ,
        drop = FALSE
    ]

    cat("\n============================\n")
    cat("ANALYSIS:", analysis_name, "\n")
    cat("============================\n")

    cat("Donors:", length(model$donors), "\n")

    cat(
        "Significant pathways (FDR < 0.05):",
        sum(cam$FDR < 0.05),
        "\n"
    )

    cat("\nTOP 10 PATHWAYS\n")
    print(head(cam, 10))

    cat("\nTARGET METABOLIC PATHWAYS\n")
    print(targets)

    summary_list[[analysis_name]] <- data.frame(
        Analysis = analysis_name,
        Pathway = rownames(targets),
        targets,
        row.names = NULL
    )
}

final_summary <- do.call(
    rbind,
    summary_list
)

cat("\nFINAL CAMERA SUMMARY\n")
cat("============================\n")

print(final_summary)

write.csv(
    final_summary,
    file.path(out_dir, "CAMERA_Target_Summary.csv"),
    row.names = FALSE
)

cat("\nCAMERA VALIDATION COMPLETED\n")
