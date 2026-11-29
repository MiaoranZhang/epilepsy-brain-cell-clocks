stopifnot(nzchar(Sys.getenv("CLOCK_DATA_ROOT")))
# Refit selected features in the exact original sampled nuclei. Output has no cell identifiers.
root <- Sys.getenv("CLOCK_DATA_ROOT")
work <- file.path(root, "tf_clock_20261117")

suppressPackageStartupMessages({library(MAST); library(Matrix); library(data.table)})
stopifnot(as.character(packageVersion("MAST")) == "1.16.0")
genes <- c("DOC2A","FOSB","FOS","JUND")
cohorts <- "Healthy"
celltype <- "Excitatory_Neurons"
sweep <- FALSE
for (co in cohorts) {
    key <- paste0(co,"_",celltype)
    m <- as.data.frame(fread(file.path(work, "provenance", paste0("MAST_cells_",key,".tsv.gz"))))
    rownames(m) <- m$cell_id
    m$gender <- factor(m$gender)
    frozen <- unique(fread(file.path(work,"results",paste0("MAST_",key,".tsv")))[gene %in% genes, .(gene,coef,p)])
    obj <- readRDS(file.path(root,"resources/brain_clock/training_data_so_final.rds"))
    mat <- as.matrix(obj@assays$RNA@data[genes, m$cell_id,drop=FALSE])
    form <- ~cond+gender+cngeneson
    rm(obj); invisible(gc())
    fit <- zlm(form, FromMatrix(mat, cData=m, fData=data.frame(primerid=genes,row.names=genes)),parallel=sweep)
    cc <- coef(fit,"C"); dd <- coef(fit,"D")
    expect <- function(cond, age=0) {
        v <- setNames(numeric(ncol(cc)), colnames(cc)); v["(Intercept)"] <- 1
        v["cond"] <- cond
        if ("age" %in% names(v)) v["age"] <- age
        drop(cc %*% v) * plogis(drop(dd %*% v))
    }
    original <- expect(1)-expect(0)
    adult <- expect(55)-expect(45)
    chk <- data.frame(cohort=co,gene=names(original),stored=frozen$coef[match(names(original),frozen$gene)],refit_at_origin=unname(original),adult_contrast=unname(adult))
    cat("AUDIT_HEADER\t",paste(names(chk),collapse="\t"),"\n",sep="")
    for (ii in seq_len(nrow(chk))) cat("AUDIT_ROW\t",paste(unlist(chk[ii,]),collapse="\t"),"\n",sep="")
    stopifnot(max(abs(chk$stored-chk$refit_at_origin))<1e-5)
}
