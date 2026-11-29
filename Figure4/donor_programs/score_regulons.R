# Donor-by-subclass transcriptomic target-program scores. One row per donor per fit.
root <- Sys.getenv("CLOCK_DATA_ROOT", unset = NA_character_)
if (is.na(root)) stop("Set CLOCK_DATA_ROOT to the analysis data directory.")
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
models <- file.path(dirname(normalizePath(script)), "..", "..", "Figure3", "donor_models")
suppressPackageStartupMessages(library(data.table))
j <- file.path(root,"joint_exc_20261118")
m <- fread(file.path(j,"results/donor_subtype_input.tsv"))
source(file.path(models, "read_donor_counts.R"))
counts <- read_donor_counts(j,m)
# Reuse the exact estimability/collinearity handling of the Figure 3 design.
source(file.path(models, "design.R"))
e <- fread(file.path(root,"tf_clock_20261117/network_Excitatory_Neurons/all_regulon_edges.tsv.gz"))
e <- e[TF %in% c("FOS","FOSB")]
message(paste(unique(e$program), collapse=", "))
stopifnot(all(grepl("[+]\\)$",e$program)))
omit <- c("FOS","FOSB","DOC2A")
universe <- setdiff(rownames(counts),omit)
make_set <- function(tf) sort(unique(setdiff(e[TF==tf,target],omit)))
a <- make_set("FOSB"); b <- make_set("FOS")
sets <- list(FOSB_full=a, FOS_full=b)
out <- list()
for (st in c("L4 IT","L5 IT")) {
    ix <- which(m$subtype==st)
    md <- m[ix]
    stopifnot(!anyDuplicated(md$donor),sum(md$case)==60,nrow(md)==202)
    # Midranks across background genes in each individual sample; scaling by a sample library factor does not change ranks.
    ranks <- apply(counts[universe,ix,drop=FALSE],2L,function(x) 100*(rank(x,ties.method="average")-1)/(length(x)-1))
    for (label in names(sets)) {
        gs <- intersect(sets[[label]],universe)
        stopifnot(length(gs)>0)
        values <- colMeans(ranks[gs,,drop=FALSE])
        mode <- "all"
        d <- md; x <- design(d,FALSE)
        fit <- lm.fit(x,values)
        jcase <- match("case",colnames(x))
        inv <- solve(crossprod(x))
        lever <- rowSums((x%*%inv)*x)
        w <- as.vector(fit$residuals)/(1-lever)
        meat <- crossprod(x*w)
        se <- sqrt((inv%*%meat%*%inv)[jcase,jcase])
        ef <- unname(fit$coefficients[jcase])
        ci <- qt(.975,fit$df.residual)*se
        out[[length(out)+1L]] <- data.table(subtype=st,program=label,mode=mode,n_case=sum(d$case),n_reference=sum(1-d$case),n_target_source=length(sets[[label]]),n_target_measured=length(gs),effect=ef,lo=ef-ci,hi=ef+ci,p=2*pt(-abs(ef/se),fit$df.residual))
    }
}
out <- rbindlist(out)
out[,family:="full_4"]
out[,q:=p.adjust(p,"BH"),by=.(mode,family)]
write.table(as.data.frame(out),file=stdout(),sep="\t",row.names=FALSE,quote=FALSE)
