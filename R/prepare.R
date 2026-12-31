# Local multivariate Gaussian EM followed by conditional means, or predictive mean matching.
local_fill <- function(z,method) {
    dep(if(method=="EM") "norm" else "mice")
    u <- z
    for(i in which(rowSums(is.na(z))>0)) {
        y <- z[i,]; obs <- is.finite(y)
        if(sum(obs)<5L||stats::sd(y[obs])==0) stop("Insufficient target variation")
        r <- suppressWarnings(stats::cor(t(z),y,use="pairwise.complete.obs")[,1])
        r[i] <- NA_real_
        ix <- utils::head(order(-abs(r),na.last=NA),min(5L,sum(obs)-3L))
        if(!length(ix)) stop("No usable predictor")
        x <- t(z[ix,,drop=FALSE])
        if(method=="PMM") {
            for(j in seq_len(ncol(x))) x[is.na(x[,j]),j] <- stats::median(x[,j],na.rm=TRUE)
            u[i,!obs] <- mice::mice.impute.pmm(y,obs,x,donors=min(5L,sum(obs)))
        } else {
            mat <- cbind(y,x); s <- norm::prelim.norm(mat)
            theta <- norm::em.norm(s,showits=FALSE)
            par <- norm::getparam.norm(s,theta)
            for(j in which(!obs)) {
                k <- which(is.finite(mat[j,]))
                u[i,j] <- par$mu[1]+if(!length(k)) 0 else
                    sum(par$sigma[1,k]*solve(par$sigma[k,k,drop=FALSE],mat[j,k]-par$mu[k]))
            }
        }
    }
    u
}
aslog <- function(d) if(d$scale=="linear") log2(d$x) else d$x
unlog <- function(y,d) if(d$scale=="linear") 2^y else y
prepare_analysis <- function(result,target=c("PCA","limma","PLS-DA","custom"),
    transformation="log2",imputation="none",scaling=NULL,id=NULL,
    incomplete="error",lambda=1,max_missing=.2,seed=31L,allow_adjusted=FALSE) {
    target <- match.arg(target)
    if(is.null(scaling)) scaling <- if(target %in% c("PCA","PLS-DA")) "center" else "none"
    stopifnot(scaling %in% c("none","center","auto","pareto","range","power"),
        transformation %in% c("linear","log2","log10","glog","original"),
        imputation %in% c("none",fill_methods),incomplete %in% c("error","drop"),
        scalar_num(lambda,.Machine$double.eps,Inf))
    if(target=="limma" && (scaling!="none"||transformation!="log2"))
        stop("The limma preset requires unscaled log2 values")
    if(inherits(result,"eoc_suite")||inherits(result,"eoc_result")) {
        if(is.null(id)) id <- result$selected
        if(length(id)!=1L||is.na(id)||!id %in% names(result$fits)) stop("Choose a fitted ID")
        d <- result$plan$design; f <- result$fits[[id]]
        if(target=="limma" && !allow_adjusted && (grepl("combat|limma|eigenms",id) || "batch" %in% d$prior))
            stop("Prefer including batch in the model. Override only for sensitivity analysis")
        if(anyNA(f$factors[d$m$type=='sample'])) stop("Some normalization factors are undefined")
        d$x <- d$x[f$supported,,drop=FALSE]
        if(!is.null(d$annotations)) d$annotations <- d$annotations[f$supported,,drop=FALSE]
        d$x[,colnames(f$x)] <- f$x[f$supported,,drop=FALSE]
    } else d <- result
    if(target=='limma' && !allow_adjusted && 'batch' %in% d$prior) stop('Prior batch adjustment declared')
    if(!nrow(d$x)) stop("No supported variables")
    bio <- d$m$type=="sample"
    mask <- is.na(d$x)&FALSE
    if(imputation!="none") {
        a <- impute_biological(d,imputation,max_missing=max_missing,seed=seed)
        d$x <- a$x; mask <- a$imputed
    }
    z <- aslog(d)[,bio,drop=FALSE]
    m <- d$m[bio,,drop=FALSE]
    if(transformation=="original") transformation <- if(is.null(d$source_scale)) d$scale else d$source_scale
    if(scaling=="power" && transformation!="linear") stop("Power scaling requires linear values")
    v <- switch(transformation,linear=2^z,log2=z,log10=z*log10(2),glog=asinh(2^z/lambda)/log(2))
    if(scaling=="power") v <- sqrt(v)
    if(any(is.infinite(v))) stop("Transformation overflow")
    multi <- target %in% c("PCA","PLS-DA")
    bad <- rowSums(is.finite(v))<2 | (multi & rowSums(is.na(v))>0)
    if(multi||scaling %in% c("auto","pareto","range")) bad <- bad | apply(v,1,stats::sd,na.rm=TRUE)==0
    if(any(bad)&&incomplete=="error") stop("Unusable features. Inspect missingness or select incomplete='drop'")
    dropped <- rownames(v)[bad]; v <- v[!bad,,drop=FALSE]
    if(!nrow(v)) stop("No usable features")
    ctr <- if(scaling=="none") rep(0,nrow(v)) else rowMeans(v,na.rm=TRUE)
    div <- switch(scaling,auto=apply(v,1,stats::sd,na.rm=TRUE),
      pareto=sqrt(apply(v,1,stats::sd,na.rm=TRUE)),
      range=apply(v,1,function(a)diff(range(a,na.rm=TRUE))),rep(1,nrow(v)))
    v <- (v-ctr)/div
    im <- mask[rownames(v),bio,drop=FALSE]
    list(x=if(multi)t(v) else v,metadata=m,imputed=if(multi)t(im) else im,
         dropped=dropped,center=ctr,divisor=div,target=target,transformation=transformation,
         scaling=scaling,imputation=imputation,lambda=lambda,seed=seed)
}
