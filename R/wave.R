wave_plan <- function(d,policy,methods,k,components,cutoff) {
    if(is.null(methods)) return(NULL)
    stopifnot(is.character(methods),length(methods)>0,
        all(methods %in% c("complete",fill_methods)),scalar_num(k,1,1e6,TRUE),
        scalar_num(components,2,100,TRUE),scalar_num(cutoff,0,1))
    b <- which(d$m$type=="sample")
    order_col <- if("global_order" %in% names(d$m)) "global_order" else "order"
    time <- d$m[[order_col]][b]
    reasons <- character()
    if(!is.numeric(time) || any(!is.finite(time)) || anyDuplicated(time))
        reasons <- c(reasons,"need unique numeric global_order across biological samples")
    if(length(b)<max(12,components+2)) reasons <- c(reasons,"too few biological injections")
    f <- policy$features
    masks <- lapply(unique(methods),function(method) {
        use <- f$screen & f$can_impute
        if(method=="complete") use <- use & f$missing==0
        use
    })
    names(masks) <- unique(methods)
    menu <- do.call(rbind,lapply(names(masks),function(method){
        use <- masks[[method]]; why <- reasons
        if(sum(use)<max(components+1,if(method %in% c("knn_tn","knn_cr")) k+1 else 3))
            why <- c(why,"too few eligible features")
        if(any(colSums(is.finite(d$x[use,b,drop=FALSE]))==0))
            why <- c(why,"empty biological injection after filtering")
        needs <- c("WaveICA2.0","JADE","corpcor")
        if(anyNA(d$x[use,b,drop=FALSE])) needs <- c(needs,
            switch(method,missForest="missForest",QRILC="imputeLCMD",EM="norm",PMM="mice",NULL))
        missing <- needs[!vapply(needs,function(z)nzchar(system.file(package=z)),logical(1))]
        if(length(missing)) why <- c(why,paste("install",paste(missing,collapse=", ")))
        data.frame(method=method,n_features=sum(use),temporary=sum(is.na(d$x[use,b,drop=FALSE])),
            eligible=!length(why),reason=paste(why,collapse=" / "))
    }))
    list(menu=menu,masks=masks,order_col=order_col,k=k,components=components,cutoff=cutoff)
}
wave_fit <- function(plan,method) {
    dep("WaveICA2.0")
    w <- plan$wave; d <- plan$design
    use <- w$masks[[method]]
    b <- which(d$m$type=="sample")
    time <- d$m[[w$order_col]]
    b <- b[order(time[b])]
    ids <- which(use); ids <- ids[order(rownames(d$x)[ids],method="radix")]
    z <- d$x[ids,b,drop=FALSE]
    orig_na <- is.na(z)
    if(any(orig_na)) {
        f <- fill_log(if(d$scale=="linear") log2(z) else z,method,plan$seed,w$k)
        z[orig_na] <- if(d$scale=="linear") 2^f[orig_na] else f[orig_na]
    }
    raw <- if(d$scale=="linear") z else 2^z
    if(any(!is.finite(raw)) || any(raw<=0)) stop("Invalid linear input to WaveICA")
    old <- options(mc.cores=1L); on.exit(options(old))
    log <- utils::capture.output(
        res <- with_seed(plan$seed,suppressPackageStartupMessages(
            WaveICA2.0::WaveICA_2.0(data=t(raw),Injection_Order=time[b],
                                   alpha=0,Cutoff=w$cutoff,K=w$components))))
    corr <- t(res$data_wave)
    if(!identical(dimnames(corr),dimnames(raw)) || !identical(dim(corr),dim(raw)))
        stop("WaveICA output dimensions or IDs changed")
    corr[orig_na] <- NA_real_
    bad <- rowSums((!is.finite(corr) | corr<=0) & !orig_na)>0
    if(all(bad)) stop("No valid positive WaveICA output rows")
    keep <- !bad
    # Return biological injections only. No QC can be mistaken for corrected.
    y <- d$x[,d$m$type=="sample",drop=FALSE]
    u <- corr[keep,,drop=FALSE]
    y[ids[keep],match(colnames(u),colnames(y))] <- if(d$scale=="linear") u else log2(u)
    reason <- plan$missingness$features$reason
    reason[!use & reason==""] <- "incomplete feature"
    reason[ids[bad]] <- "nonpositive or invalid WaveICA output"
    use[ids[bad]] <- FALSE
    mask <- matrix(FALSE,nrow(y),ncol(y),dimnames=dimnames(y))
    mask[ids,match(colnames(corr),colnames(y))] <- orig_na
    stopifnot(identical(is.na(y),is.na(d$x[,d$m$type=="sample",drop=FALSE])))
    list(x=y,supported=use,reason=reason,temporary_mask=mask,method=method)
}
wave_runs <- function(p) {
    if(is.null(p$wave)) return(NULL)
    tab <- p$wave$menu
    tab$corrected <- 0L; tab$status <- "ineligible"
    fits <- list()
    for(i in which(tab$eligible)) {
        method <- tab$method[i]
        a <- tryCatch(wave_fit(p,method),error=function(e) conditionMessage(e))
        if(is.character(a)) {
            tab$reason[i] <- a; tab$status[i] <- "failed"
        } else {
            fits[[method]] <- a
            tab$corrected[i] <- sum(a$supported)
            tab$status[i] <- "exploratory"
        }
    }
    list(summary=tab,fits=fits)
}
export_waveica <- function(result,path,method,reason) {
    f <- result$wave$fits[[method]]
    if(is.null(f) || !is.character(reason) || length(reason)!=1 || is.na(reason) ||
       !nzchar(trimws(reason))) stop("Choose a successful exploratory fit and give a reason")
    if(file.exists(path)) stop("Use a new directory")
    if(!dir.create(path,recursive=TRUE)) stop("Cannot create directory")
    file <- function(n) file.path(path,n)
    saveRDS(result$plan,file("plan.rds"))
    saveRDS(f$x,file("biological.rds"))
    utils::write.csv(f$x,file("biological.csv"))
    utils::write.csv(f$temporary_mask,file("temporary-mask.csv"))
    utils::write.csv(data.frame(feature=rownames(f$x),corrected=f$supported,
       reason=f$reason),file("features.csv"),row.names=FALSE)
    write_audit(result,file)
    writeLines(c("Exploratory WaveICA, biological samples only. Original missing mask restored.",
        paste("Method",method),paste("Reason",reason),paste("Seed",result$plan$seed),
        utils::capture.output(utils::sessionInfo())),file("run.txt"))
    writeLines(c("library(easyOmicsCorrect)","p <- readRDS('plan.rds')",
        "r <- compare_pipelines(p)",sprintf("fit <- r$wave$fits[['%s']]",method),
        "stopifnot(isTRUE(all.equal(fit$x, readRDS('biological.rds'))),",
        "  identical(fit$supported, read.csv('features.csv')$corrected))"),file("replay.R"))
    sums <- tools::md5sum(list.files(path,full.names=TRUE))
    utils::write.csv(data.frame(name=basename(names(sums)),md5=unname(sums)),
                     file("checksums.csv"),row.names=FALSE)
    invisible(method)
}
