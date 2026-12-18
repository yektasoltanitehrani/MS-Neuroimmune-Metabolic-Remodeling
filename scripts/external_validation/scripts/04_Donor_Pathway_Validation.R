
suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
})

pb_dir <- "external_validation/pseudobulk"
out_dir <- "external_validation/results/Pathway_Scores"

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

# Load Hallmark gene sets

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

target_sets <- hallmark_sets[
    grep(
        "oxidative.phosphorylation|fatty.acid.metabolism",
        names(hallmark_sets),
        ignore.case = TRUE
    )
]

stopifnot(length(target_sets) == 2)

# Load and normalize pseudobulk counts

load_data <- function(analysis_name) {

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

    meta <- read.csv(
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

    rownames(meta) <- meta$donor_id

    donors <- colnames(mg_counts)

    stopifnot(
        setequal(donors, colnames(as_counts)),
        all(donors %in% rownames(meta))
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

    mg_genes <- rownames(mg)[
        rowSums(cpm(mg) >= 1) >= 4
    ]

    as_genes <- rownames(ast)[
        rowSums(cpm(ast) >= 1) >= 4
    ]

    genes <- intersect(mg_genes, as_genes)

    mg_log <- cpm(
        mg,
        log = TRUE,
        prior.count = 2
    )

    as_log <- cpm(
        ast,
        log = TRUE,
        prior.count = 2
    )

    return(list(
        MG = mg_log,
        AS = as_log,
        genes = genes,
        donors = donors,
        meta = meta
    ))
}

datasets <- lapply(analyses, load_data)
names(datasets) <- analyses

# Fixed gene universe

fixed_genes <- Reduce(
    intersect,
    c(
        list(common_genes),
        lapply(datasets, function(x) x$genes)
    )
)

stopifnot(length(fixed_genes) == 10076)

target_sets <- lapply(
    target_sets,
    function(x) intersect(x, fixed_genes)
)

cat("DONOR-LEVEL PATHWAY VALIDATION\n")
cat("================================\n")

cat("Fixed genes:", length(fixed_genes), "\n")

cat("\nPATHWAY COVERAGE\n")
print(lengths(target_sets))

all_scores <- list()
all_stats <- list()

for (analysis_name in analyses) {

    dat <- datasets[[analysis_name]]

    donors <- dat$donors

    mg <- dat$MG[fixed_genes, donors, drop = FALSE]
    ast <- dat$AS[fixed_genes, donors, drop = FALSE]

    # Standardize each gene within each cell type

    standardize <- function(mat) {

        gene_mean <- rowMeans(mat)
        gene_sd <- apply(mat, 1, sd)

        gene_sd[
            !is.finite(gene_sd) | gene_sd == 0
        ] <- 1

        sweep(
            sweep(mat, 1, gene_mean, "-"),
            1,
            gene_sd,
            "/"
        )
    }

    mg_z <- standardize(mg)
    as_z <- standardize(ast)

    scores <- list()
    stats <- list()

    for (pathway in names(target_sets)) {

        genes <- target_sets[[pathway]]

        mg_score <- colMeans(
            mg_z[genes, , drop = FALSE]
        )

        as_score <- colMeans(
            as_z[genes, , drop = FALSE]
        )

        delta <- mg_score - as_score

        group <- dat$meta[
            donors,
            "lesion_type"
        ]

        stopifnot(all(group %in% c("Ctrl", "CA")))

        score_df <- data.frame(
            Analysis = analysis_name,
            Pathway = pathway,
            Donor = donors,
            Group = group,
            MG_Score = mg_score,
            AS_Score = as_score,
            Delta = delta,
            row.names = NULL
        )

        ctrl <- delta[group == "Ctrl"]
        ca <- delta[group == "CA"]

        test <- wilcox.test(
            ca,
            ctrl,
            alternative = "two.sided",
            exact = TRUE
        )

        U <- as.numeric(test$statistic)

        rank_biserial <- (
            2 * U / (length(ca) * length(ctrl))
        ) - 1

        stat_df <- data.frame(
            Analysis = analysis_name,
            Pathway = pathway,
            Genes = length(genes),
            N_Control = length(ctrl),
            N_CA = length(ca),
            Mean_Control = mean(ctrl),
            Mean_CA = mean(ca),
            Difference = mean(ca) - mean(ctrl),
            U = U,
            P_value = test$p.value,
            Rank_biserial = rank_biserial
        )

        scores[[pathway]] <- score_df
        stats[[pathway]] <- stat_df
    }

    score_table <- do.call(rbind, scores)
    stat_table <- do.call(rbind, stats)

    stat_table$Holm_P <- p.adjust(
        stat_table$P_value,
        method = "holm"
    )

    cat("\n================================\n")
    cat("ANALYSIS:", analysis_name, "\n")
    cat("================================\n")

    cat("\nDONOR SCORES\n")
    print(score_table, row.names = FALSE)

    cat("\nPATHWAY STATISTICS\n")
    print(stat_table, row.names = FALSE)

    all_scores[[analysis_name]] <- score_table
    all_stats[[analysis_name]] <- stat_table
}

final_scores <- do.call(rbind, all_scores)
final_stats <- do.call(rbind, all_stats)

write.csv(
    final_scores,
    file.path(out_dir, "Donor_Pathway_Scores.csv"),
    row.names = FALSE
)

write.csv(
    final_stats,
    file.path(out_dir, "Donor_Pathway_Statistics.csv"),
    row.names = FALSE
)

cat("\nFINAL PATHWAY SCORE SUMMARY\n")
cat("================================\n")

print(final_stats, row.names = FALSE)

cat("\nDONOR-LEVEL PATHWAY VALIDATION COMPLETED\n")
