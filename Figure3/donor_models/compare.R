P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
code_dir <- dirname(normalizePath(script_path, mustWork=TRUE))
library(data.table)
library(edgeR)
setDTthreads(1)
out <- file.path(O,"results")
md <- fread(file.path(out,"donor_subtype_input.tsv"))
fam <- unique(fread(file.path(P, "tf_clock_20261117/provenance/fixed_gene_families.tsv"))[cell_type=="Excitatory_Neurons" & family=="clock", .(gene, family)])
stopifnot(nrow(fam)==3922L)
source(file.path(code_dir,"read_donor_counts.R"))
counts <- read_donor_counts(O,md)
stopifnot(ncol(counts)==nrow(md), all(counts>=0),length(unique(md$cohort))==4)
subtypes <- sort(unique(md$subtype))
stopifnot(length(subtypes)>0)
cohorts <- sort(unique(md$cohort))
modes <- c("all",paste0("omit_",cohorts),"age_by_cohort")
adjust <- function(p) { out <- p.adjust(replace(p,is.na(p),1),"BH"); out[is.na(p)] <- NA_real_; out }
source(file.path(code_dir,"design.R"))
fit_one <- function(st) {
    out2 <- list()
    for(mode in modes) {
        selected <- which(md$subtype==st & md$cohort!=sub("^omit_","",mode))
        d <- md[selected]; X <- design(d,mode=="age_by_cohort")
        if(is.null(X)) {
            tab <- copy(fam)
            tab[,c("log2FC","p","q_within"):=.(NA_real_,NA_real_,NA_real_)]
            tab[,model:=mode];tab[,subtype:=st];out2[[mode]] <- tab
            next
        }
        y <- calcNormFactors(DGEList(counts=counts[,selected,drop=FALSE]))
        y <- estimateDisp(y,X,robust=TRUE)
        result <- topTags(glmQLFTest(glmQLFit(y,X,robust=TRUE),coef="case"),n=Inf,sort.by="none")$table
        res <- data.table(gene=rownames(result),log2FC=result$logFC,p=result$PValue)
        tab <- merge(fam,res,by="gene",all.x=TRUE);tab[,q_within:=adjust(p),by=family]; tab[,model:=mode];tab[,subtype:=st];out2[[mode]] <- tab
        cat("DONE",st,mode,"\n")
    }
    rbindlist(out2,use.names=TRUE)
}
parts <- parallel::mclapply(subtypes,fit_one,mc.cores=if (.Platform$OS.type=="windows") 1L else 9L,mc.preschedule=FALSE)
if(any(vapply(parts,inherits,logical(1),"try-error"))) {print(parts[vapply(parts,inherits,logical(1),"try-error")]);stop("partial fits")}
de <- rbindlist(parts)
de[,q_joint:=adjust(p),by=.(model,family)]
fwrite(de,file.path(out,"expression.tsv.gz"),sep="\t")
