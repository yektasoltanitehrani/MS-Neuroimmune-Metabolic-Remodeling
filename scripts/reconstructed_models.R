# Candidate reconstruction of the missing edgeR and limma-voom scripts.
# Not the original session code; not executed or numerically validated here.
# Uses archived DE row names to reproduce the tested gene universe, rather than
# guessing the historical filter thresholds. This is a result-assisted rerun.
# Run optionally: Rscript scripts/reconstructed_models.R /path/to/MS_Project
# Outputs never overwrite the archived results.
suppressPackageStartupMessages({library(edgeR); library(limma)})
args <- commandArgs(trailingOnly = TRUE)
project <- if (length(args)) path.expand(args[1]) else getwd()
res <- file.path(project, "results")
out <- file.path(res, "reconstructed")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_table <- function(name) read.csv(file.path(res,name),row.names=1,check.names=FALSE)
load_pb <- function(prefix) {
    counts <- as.matrix(read_table(paste0(prefix,"_pseudobulk_counts.csv")))
    meta <- read_table(paste0(prefix,"_pseudobulk_metadata.csv"))
    stopifnot(setequal(colnames(counts),rownames(meta)), all(is.finite(counts)),
              all(counts>=0), all(counts==floor(counts)))
    list(counts=counts, meta=meta[colnames(counts),,drop=FALSE])
}
run_de <- function(prefix, archived, excluded=character()) {
    pb <- load_pb(prefix)
    donors <- rownames(pb$meta)[pb$meta$lesion_type %in% c("Ctrl","CA")]
    donors <- setdiff(donors,excluded)
    group <- factor(pb$meta[donors,"lesion_type"], levels=c("Ctrl","CA"))
    stopifnot(all(table(group)>=3))
    genes <- rownames(read_table(archived))
    stopifnot(all(genes %in% rownames(pb$counts)))
    y <- DGEList(pb$counts[genes,donors,drop=FALSE],group=group)
    y <- calcNormFactors(y,method="TMM")
    design <- model.matrix(~group)
    y <- estimateDisp(y,design,robust=TRUE)
    fit <- glmQLFit(y,design,robust=TRUE)
    tab <- topTags(glmQLFTest(fit,coef=2),n=Inf,sort.by="none")$table
    write.csv(tab,file.path(out,archived))
}
run_de("myeloid","Myeloid_CA_vs_Control_Main_DE.csv")
run_de("myeloid","Myeloid_CA_vs_Control_Sensitivity_DE.csv",c("CO74","CO85"))
run_de("astrocyte","Astrocyte_CA_vs_Control_Main_DE.csv")
run_de("astrocyte","Astrocyte_CA_vs_Control_Sensitivity_DE.csv",c("CO41","CO85"))
mg <- load_pb("myeloid"); ast <- load_pb("astrocyte")
run_interaction <- function(archived,excluded=character()) {
    donors <- rownames(mg$meta)[mg$meta$lesion_type %in% c("Ctrl","CA")]
    donors <- setdiff(donors,excluded)
    stopifnot(all(donors %in% rownames(ast$meta)),
              all(as.character(mg$meta[donors,"lesion_type"])==as.character(ast$meta[donors,"lesion_type"])))
    genes <- rownames(read_table(archived))
    stopifnot(all(genes %in% rownames(mg$counts)),all(genes %in% rownames(ast$counts)))
    m <- calcNormFactors(DGEList(mg$counts[,donors,drop=FALSE]),method="TMM")
    a <- calcNormFactors(DGEList(ast$counts[,donors,drop=FALSE]),method="TMM")
    counts <- cbind(m$counts[genes,,drop=FALSE],a$counts[genes,,drop=FALSE])
    lib <- c(m$samples$lib.size*m$samples$norm.factors,a$samples$lib.size*a$samples$norm.factors)
    n <- length(donors)
    colnames(counts) <- c(paste0("MG_",donors),paste0("AS_",donors))
    info <- data.frame(Donor=factor(rep(donors,2)),MG=rep(c(1,0),each=n),Lesion=rep(mg$meta[donors,"lesion_type"],2))
    info$MG_CA <- info$MG*as.numeric(info$Lesion=="CA")
    design <- model.matrix(~0+Donor+MG+MG_CA,data=info)
    stopifnot(qr(design)$rank==ncol(design))
    v <- voom(counts,design,lib.size=lib,normalize.method="none",plot=FALSE)
    fit <- eBayes(lmFit(v,design))
    tab <- topTable(fit,coef="MG_CA",number=Inf,sort.by="none")
    write.csv(tab,file.path(out,archived))
}
run_interaction("CellType_Disease_Interaction_Main.csv")
run_interaction("CellType_Disease_Interaction_Sensitivity.csv",c("CO41","CO74","CO85"))
message("Candidate model outputs saved under results/reconstructed. Compare with archived tables before claiming reproduction.")
