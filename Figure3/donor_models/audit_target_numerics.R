P <- normalizePath(Sys.getenv("CLOCK_DATA_ROOT", unset=NA_character_), mustWork=TRUE)
O <- file.path(P,"joint_exc_20261118")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
code_dir <- dirname(normalizePath(script_path, mustWork=TRUE))
suppressPackageStartupMessages({library(data.table);library(edgeR)})
stopifnot(packageVersion("edgeR")=="4.4.2")
setDTthreads(1)
md <- fread(file.path(O,"results/donor_subtype_input.tsv"))
source(file.path(code_dir,"read_donor_counts.R"))
counts <- read_donor_counts(O,md)
source(file.path(code_dir,"design.R"))
audit <- function(st,mode) {
    selected <- which(md$subtype==st & md$cohort!=sub('^omit_','',mode))
    d <- md[selected]
    X <- design(d,mode=='age_by_cohort')
    N <- X[,colnames(X)!="case",drop=FALSE]
    y <- calcNormFactors(DGEList(counts=counts[,selected,drop=FALSE]))
    y <- estimateDisp(y,X,robust=TRUE)
    qfit <- glmQLFit(y,X,robust=TRUE)
    Q <- glmQLFTest(qfit,coef="case")$table
    L <- glmLRT(qfit,coef="case")$table
    # edgeR:::glmLRT chooses this same dispersion for the reduced model.
    ave <- if(is.null(qfit$average.ql.dispersion)) 1 else qfit$average.ql.dispersion
    phi <- qfit$dispersion/ave
    stopifnot(length(phi)==1)
    keep <- if(st=="L4 IT") c("DOC2A","RASAL1") else "DOC2A"
    sel <- match(keep,rownames(y$counts))
    of <- as.numeric(getOffset(y))
    ws <- if(is.null(qfit$weights)) matrix(1,nrow=length(sel),ncol=length(of)) else as.matrix(qfit$weights)[sel,,drop=FALSE]
    null <- glmFit(y$counts[sel,,drop=FALSE],design=N,dispersion=phi,offset=of,weights=ws,prior.count=0)
    records <- list()
    for (g in keep) {
        idx <- match(g,rownames(qfit))
        yy <- as.numeric(y$counts[g,])
        wt <- as.numeric(ws[match(g,keep),]);stopifnot(length(wt)==length(yy),all(wt>0))
        for (name in c("full","null")){
            fit <- if(name=="full") qfit else null
            mat <- if(name=="full") X else N
            i <- match(g,rownames(fit));stopifnot(!is.na(i))
            mu <- as.numeric(fit$fitted.values[i,])
            dev <- function(mm) 2*sum(wt*(dnbinom(yy,mu=yy,size=1/phi,log=TRUE)-dnbinom(yy,mu=mm,size=1/phi,log=TRUE)))
            # Optimize an independently evaluated NB log likelihood using a QR basis.
            z <- qr.Q(qr(mat));size <- 1/phi
            getmu <- function(b) exp(of+drop(z%*%b))
            nll <- function(b) -sum(wt*dnbinom(yy,mu=getmu(b),size=size,log=TRUE))
            grad <- function(b) {mm<-getmu(b);-drop(crossprod(z,wt*(yy-mm)/(1+phi*mm)))}
            hess <- function(b) {mm<-getmu(b);crossprod(z,z*as.numeric(wt*mm*(1+phi*yy)/(1+phi*mm)^2))}
            b0 <- drop(crossprod(z,log(mu)-of))
            # Independent start from log counts with a small offset for zeros.
            initial <- drop(crossprod(z,log(yy+.5)-of))
            op <- nlminb(initial,nll,gradient=grad,hessian=hess,control=list(eval.max=2000,iter.max=1000,rel.tol=1e-13,x.tol=1e-13))
            # One Newton refinement permits evaluation of the score at floating-point precision.
            opt <- op$par-solve(hess(op$par),grad(op$par))
            direct <- dev(mu); independently <- dev(getmu(opt))
            records[[length(records)+1]] <- data.table(subtype=st,gene=g,model=name,analysis_model=mode,
                n_donors=nrow(d),positive_donors=sum(yy>0),design_rank=ncol(mat),edgeR_version=as.character(packageVersion("edgeR")),
                QL_NB_parameter=qfit$dispersion,average_QL_dispersion=ave,effective_NB_phi=phi,
                min_weight=min(wt),max_weight=max(wt),edgeR_iterations=as.integer(fit$iter[i]),edgeR_failed=as.logical(fit$failed[i]),
                stored_NB_deviance=as.numeric(fit$deviance[i]),direct_deviance_at_edgeR_mu=direct,
                independent_optimum_deviance=independently,edgeR_minus_independent=direct-independently,
                independent_optimizer_status=op$convergence,independent_QR_score=max(abs(grad(opt))),
                edgeR_QR_score=max(abs(grad(b0))),max_abs_mu_difference=max(abs(mu-getmu(opt))),
                reported_case_log2FC=Q[g,"logFC"],reported_QL_p=Q[g,"PValue"],reported_matched_NB_LR=L[g,"LR"])
        }
    }
    rbindlist(records)
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==0L || identical(args,'sensitivity'))
modes <- if(length(args)) c(paste0('omit_',sort(unique(md$cohort))),'age_by_cohort') else 'all'
jobs <- expand.grid(subtype=c('L4 IT','L5 IT'),mode=modes,stringsAsFactors=FALSE)
a <- parallel::mclapply(seq_len(nrow(jobs)),function(j) audit(jobs$subtype[j],jobs$mode[j]),mc.cores=min(3L,nrow(jobs)),mc.preschedule=FALSE)
if(any(vapply(a,inherits,logical(1),"try-error")))stop(paste(a,collapse="\n"))
rows <- rbindlist(a)
stopifnot(nrow(rows)==6L*length(modes))
fwrite(rows,"",sep="\t")
