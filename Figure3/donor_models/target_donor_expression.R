P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
code_dir <- dirname(normalizePath(script_path, mustWork=TRUE))
suppressPackageStartupMessages({library(data.table); library(edgeR)})
setDTthreads(2)
md <- fread(file.path(O,"results/donor_subtype_input.tsv"))
source(file.path(code_dir,"read_donor_counts.R"))
counts <- read_donor_counts(O,md)
union_file <- Sys.getenv("CLOCK_TF_MEMBERSHIP", unset=NA_character_)
union <- fread(union_file)$gene
stopifnot(length(union)==121)
message("ABSENT_FROM_MATRIX=",paste(sort(setdiff(union,rownames(counts))),collapse="|"))
message("N_MATRIX_GENES=",nrow(counts))
rows <- rbindlist(lapply(c("L4 IT","L5 IT"),function(st){
  idx <- which(md$subtype==st)
  y <- calcNormFactors(DGEList(counts=counts[,idx,drop=FALSE]))
  lcpm <- cpm(y, log=TRUE,prior.count=2)
  keep <- if(st=="L4 IT") c("DOC2A","RASAL1") else "DOC2A"
  rbindlist(lapply(keep,function(g){
    z <- copy(md[idx,.(sample,donor,cohort,subtype,case,n_cells)])
    z[,gene:=g]
    z[,raw_gene_counts:=as.numeric(y$counts[g,])]
    z[,library_size:=y$samples$lib.size]
    z[,TMM_factor:=y$samples$norm.factors]
    z[,log2_CPM_TMM:=as.numeric(lcpm[g,])]
    z
  }))
}))
stopifnot(!anyDuplicated(rows[,.(sample,gene,subtype)]),all(is.finite(rows$log2_CPM_TMM)))
fwrite(rows,"",sep="\t")
