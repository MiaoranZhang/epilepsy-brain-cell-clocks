design <- function(d, interaction) {
    if(nrow(d)==0 || length(unique(d$case))<2) return(NULL)
    model <- matrix(1,nrow(d),1,dimnames=list(NULL,"Intercept"))
    age <- d$age-mean(d$age)
    labels <- list(cohort=factor(d$cohort),age=age,sex=factor(d$sex),region=factor(d$region),schizophrenia=d$schizophrenia)
    if (interaction) {
        for(co in levels(labels$cohort)[-1]) labels[[paste0("age_in_",co)]] <- age*as.numeric(d$cohort==co)
    }
    for (v in names(labels)) {
        a <- labels[[v]]
        if(length(unique(a))<2) next
        Z <- if(is.factor(a)) model.matrix(~a)[,-1,drop=FALSE] else matrix(a,ncol=1)
        for (j in seq_len(ncol(Z))) {
            trial <- cbind(model,Z[,j])
            colnames(trial)[ncol(trial)] <- if(is.factor(a))paste0(v,"_",levels(a)[j+1]) else v
            if(qr(trial)$rank==ncol(trial)) model <- trial
        }
    }
    model <- cbind(model,case=d$case)
    stopifnot(!anyNA(model))
    if(qr(model)$rank<ncol(model) || nrow(d)<=ncol(model)) return(NULL)
    model
}
