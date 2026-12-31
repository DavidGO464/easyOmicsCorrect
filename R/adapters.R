# Independent RF implementations. Models and target levels only use training controls.
forest_fit <- function(z,m,tr,method,ntree) {
    x <- 2^z
    if(any(!is.finite(x)|x<=0)) stop("Invalid RF input")
    if(method=="tiger") {
        dep("TIGERr"); dep("pbapply")
        op <- getOption("pboptions"); on.exit(options(pboptions=op))
        v <- as.data.frame(t(x)); names(v) <- paste0("V",seq_len(ncol(v)))
        a <- data.frame(id=paste0("s",seq_len(nrow(m))),kind=ifelse(tr,"pool","test"),
            plate=paste0("p",as.integer(factor(m$batch))))
        ord <- NULL
        if(all(is.finite(m$order))) { a$time <- m$order; ord <- "time" }
        sel <- TIGERr::select_variable(v[tr,,drop=FALSE],selectVar_corMethod="pearson",
            selectVar_minNum=5,selectVar_maxNum=min(10,ncol(v)-1L))
        tab <- cbind(a,v)
        out <- TIGERr::run_TIGER(tab,tab[tr,,drop=FALSE],"id","kind","plate",col_order=ord,
            selectVar_external=sel,parallel.cores=1,ntree=ntree,
            mtry_percent=c(.4,.8),nodesize_percent=c(.2,.4))
        if(!identical(out$id,a$id)) stop("TIGER changed sample order")
        u <- t(as.matrix(out[,names(v),drop=FALSE]))
        dimnames(u) <- dimnames(x)
        return(log2(u))
    }
    dep("randomForest")
    out <- x
    for(i in seq_len(nrow(x))) {
        for(j in if(method=="qcrfsc") split(seq_len(nrow(m)),m$batch) else list(seq_len(nrow(m)))) {
            q <- j[tr[j]]; target <- x[i,q]
            predictors <- data.frame(time=m$order)
            if(method=="serrf") {
                predictors$batch <- factor(m$batch)
                other <- as.data.frame(t(x[-i,,drop=FALSE])); names(other) <- paste0("v",seq_len(ncol(other)))
                predictors <- cbind(predictors,other)
            }
            if(diff(range(target))==0) next
            rf <- randomForest::randomForest(predictors[q,,drop=FALSE],target,ntree=ntree,nodesize=3)
            expected <- stats::predict(rf,predictors[j,,drop=FALSE])
            out[i,j] <- x[i,j]/expected*stats::median(target)
        }
    }
    log2(out)
}
joint_fit <- function(y,d,j,h,components,lambda,cutoff) {
    m <- d$m[j,,drop=FALSE]; y0 <- y
    if(h %in% c("combat","limma")) {
        mod <- bio_design(d)[match(j,which(d$m$type=="sample")),,drop=FALSE]
        batch <- factor(m$batch)
        if(h=="combat") {
            if(any(vapply(split(seq_along(batch),batch),function(k)
                any(apply(y[,k,drop=FALSE],1,stats::sd)==0),logical(1))))
                stop("Constant within-batch feature. Filter explicitly before ComBat")
            y <- sva::ComBat(dat=y,batch=batch,mod=mod,par.prior=TRUE,prior.plots=FALSE)
        } else y <- limma::removeBatchEffect(y,batch=batch,design=mod)
    } else if(h=="waveica") {
        dep("WaveICA")
        a <- WaveICA::WaveICA(t(2^y),batch=as.integer(factor(m$batch)),K=components,t=cutoff,alpha=0)
        y <- suppressWarnings(log2(t(a$data_wave)))
    } else if(h=="eigenms") {
        grDevices::pdf(NULL,width=12,height=12); on.exit(grDevices::dev.off())
        info <- data.frame(id=rownames(y),label=rownames(y))
        r <- ProteoMM::eig_norm1(m=y,treatment=factor(m$group),prot.info=info)
        if(r$h.c>0) y <- ProteoMM::eig_norm2(r)$norm_m
    } else if(h=="nomis") {
        # Log-scale multiple-standard regression, preserving each analyte's intercept.
        st <- flags(d,"standard")[match(rownames(y),rownames(d$x))]
        s <- t(y[st,,drop=FALSE]); s <- scale(s,scale=FALSE)
        if(sum(st)<2||qr(s)$rank<ncol(s)||nrow(s)<=ncol(s)+1) stop("Unusable standard matrix")
        y[!st,] <- t(qr.resid(qr(s),t(y[!st,,drop=FALSE])))
    } else if(h=="ruv_random") {
        ctl <- flags(d,"negative")[match(rownames(y),rownames(d$x))]
        x <- t(y); cmat <- scale(x[,ctl,drop=FALSE],scale=FALSE)
        if(sum(ctl)<components||qr(cmat)$rank<components) stop("Not enough independent negative controls")
        sv <- svd(cmat,nu=components,nv=0)
        w <- sweep(sv$u,2,sv$d[seq_len(components)],"*")
        coef <- solve(crossprod(w)+diag(lambda,components),crossprod(w,x))
        y <- t(x-w%*%coef)
    } else stop("Unknown joint correction")
    if(!identical(dim(y),dim(y0))) stop("Method changed dimensions")
    if(!is.null(rownames(y))&&!identical(rownames(y),rownames(y0))) stop("Feature order changed")
    if(!is.null(colnames(y))&&!identical(colnames(y),colnames(y0))) stop("Sample order changed")
    dimnames(y) <- dimnames(y0)
    y
}
base_fit <- function(p,h) {
    if(h=="linear") {
        a <- p$menu$id=="P5"
        p$menu$eligible[a] <- TRUE; p$menu$align[a] <- FALSE
        return(correct_pipeline(p,"P5"))
    }
    id <- c(raw="P0",align="P1",loess="P2",loess_align="P3",linear_align="P5")[[h]]
    correct_pipeline(p,id)
}
fit_one <- function(p,h,norm,impute,ntree,components,lambda,cutoff) {
    d <- p$design; m <- d$m; bio <- m$type=="sample"; tr <- p$role=="qc"
    b <- which(bio); q <- which(tr)
    if(h %in% norm_engines) {norm <- h; h <- "raw"}
    rf <- h %in% c("tiger","qcrfsc","serrf")
    combo <- h %in% c("loess_combat","loess_limma")
    init <- if(combo) "loess" else if(h %in% c("raw",qc_engines)&&!rf) h else "raw"
    f <- base_fit(p,init)
    if(combo) h <- sub("loess_","",h)
    mask <- is.na(d$x)&FALSE
    tech <- h %in% c("raw",qc_engines)
    if(h=="waveica2") {
        r <- wave_fit(p,impute)
        f$log[,b] <- if(d$scale=="linear") log2(r$x) else r$x
        f$supported <- r$supported; f$reason <- r$reason; mask[,b] <- r$temporary_mask
    } else if(rf||h %in% ext_engines) {
        j <- if(rf) which(m$type!="reserve") else b
        if(h=="waveica") {
            time <- if("global_order" %in% names(m)) m$global_order else m$order
            j <- b[order(time[b])]
        } else j <- j[order(m$id[j],method="radix")]
        if(rf&&h!="tiger") for(k in d$batches) {
            a <- sort(m$order[k[tr[k]]])
            if(any(range(a)!=range(m$order[k]))||max(diff(a))>p$max_gap*diff(range(a)))
                stop("QC gap or extrapolation")
        }
        ok <- f$supported & p$missingness$features$can_impute
        if(rf) ok <- ok & rowSums(is.na(d$x[,q,drop=FALSE]))==0
        if(impute=="complete") ok <- ok & rowSums(is.na(d$x[,b,drop=FALSE]))==0
        if(h=="nomis" && any(is.na(d$x[flags(d,"standard"),b,drop=FALSE]))) stop("Incomplete standard")
        if(h=="ruv_random" && any(is.na(d$x[flags(d,"negative"),b,drop=FALSE]))) stop("Incomplete negative control")
        if(h=="nomis" && any(!ok & flags(d,"standard"))) stop("Incomplete or excluded standard")
        if(h=="ruv_random" && any(!ok & flags(d,"negative"))) stop("Incomplete or excluded negative control")
        if(sum(ok)<switch(h,tiger=7L,eigenms=10L,waveica=components+1L,2L)) stop("Insufficient eligible analytes")
        y <- f$log[ok,j,drop=FALSE]; na <- is.na(y)
        # Do not let a missing check control influence selection or fill a QC predictor.
        if(rf && anyNA(y[,!bio[j],drop=FALSE])) stop("Incomplete validation QC. Restrict to a prespecified complete panel")
        if(anyNA(y)) {
            y[,bio[j]] <- fill_log(y[,bio[j],drop=FALSE],impute,p$seed,3L)
            mask[ok,j] <- na
        }
        u <- if(rf) forest_fit(y,m[j,,drop=FALSE],tr[j],h,ntree) else joint_fit(y,d,j,h,components,lambda,cutoff)
        u[na] <- NA_real_
        bad <- rowSums(!is.finite(u)&!na)>0
        f$reason[!ok&f$reason==""] <- "insufficient support or missing input"
        f$reason[which(ok)[bad]] <- "invalid corrected signal"
        ok[ok] <- !bad
        f$supported <- ok
        f$log[ok,j] <- u[!bad,,drop=FALSE]
        if(h=="nomis") {
            st <- flags(d,"standard"); f$supported[st] <- FALSE; f$reason[st] <- "internal standard"
        }
    }
    if(!any(f$supported)) stop("No usable analytes")
    if(norm!="none") {
        j <- if(tech) seq_len(nrow(m)) else b
        ok <- f$supported & !flags(d,"standard")
        v <- 2^f$log[ok,j,drop=FALSE]
        if(nrow(v)<3L) stop("Need >=3 normalization signals")
        ref <- if(tech&&length(q)) match(q,j) else match(b,j)
        if(!length(q)||!tech) tech <- FALSE
        if(norm=="pqn") {
            v <- v/rowmed(v[,ref,drop=FALSE])
            fac <- apply(v,2,stats::median,na.rm=TRUE)
        } else {
            if(norm=="tic"&&anyNA(v[,m$type[j]!="reserve",drop=FALSE])) stop("TIC requires a common complete panel")
            fac <- if(norm=="tic") colSums(v) else apply(v,2,stats::median,na.rm=TRUE)
            fac <- fac/stats::median(fac[ref],na.rm=TRUE)
        }
        fac[colSums(is.finite(v))<max(3,ceiling(nrow(v)/2))|!is.finite(fac)|fac<=0] <- NA_real_
        if(anyNA(fac[m$type[j]!="reserve"])) stop("Unreliable normalization factors")
        f$factors[j] <- fac
        good <- is.finite(fac)
        f$log[ok,j[good]] <- sweep(f$log[ok,j[good],drop=FALSE],2,log2(fac[good]),"-")
        f$supported <- ok; f$reason[flags(d,"standard")] <- "internal standard"
    }
    f$log[!f$supported,] <- aslog(d)[!f$supported,,drop=FALSE]
    f$x <- unlog(f$log,d); f$x[!f$supported,] <- d$x[!f$supported,,drop=FALSE]
    if(h=="raw"&&norm=="none") f$x <- d$x
    if(!tech) {
        f$x[,!bio] <- d$x[,!bio,drop=FALSE]
        f$log[,!bio] <- aslog(d)[,!bio,drop=FALSE]
    }
    if(!identical(is.na(f$x),is.na(d$x))||any(is.infinite(f$x))||
       (d$scale=="linear"&&any(f$x<=0,na.rm=TRUE))||any(mask[,!bio])) stop("Output validation failed")
    f$temporary_mask <- mask; f$technical <- tech; f
}
