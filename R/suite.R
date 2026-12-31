run_suite <- function(design,methods=c("raw","align","linear","loess","loess_align"),
    normalizations="none",imputation="complete",max_missing=.20,rule="overall",
    seed=31L,span=.8,tune=FALSE,coverage=.90,ntree=300L,components=3L,
    lambda=1,cutoff=.1,limit=50L,bootstrap=200L,selection=c("native","qc_adaptive"),
    global_shift=c("unknown","plausible","unlikely")) {
    global_shift <- match.arg(global_shift)
    selection <- match.arg(selection)
    stopifnot(length(imputation)==1,imputation %in% c("complete",fill_methods),
       scalar_num(ntree,10,10000,TRUE),scalar_num(components,2,100,TRUE),
       scalar_num(lambda,1e-10,Inf),scalar_num(cutoff,0,1),scalar_num(bootstrap,0,1e5,TRUE))
    d <- design; m <- d$m
    if(!is.null(d$lipid_source)) {
        original <- d$lipid_source$snapshot$x[rownames(d$x),colnames(d$x),drop=FALSE]
        if(d$scale=="linear"&&d$mapping$zeros=="missing") original[which(original==0)] <- NA_real_
        storage.mode(original) <- "double"
        if(!identical(d$x,original)) stop("Lipid measurements changed since import. Use the original assay")
    }
    if(!any(m$type=="sample")) stop("Need biological samples")
    if("imputation" %in% d$prior && any(m$type=="qc")) stop("Use original QC measurements before imputation")
    menu <- generate_pipelines(d,methods,normalizations,limit,seed=seed)
    tuning <- NULL
    if(tune && any(menu$eligible & grepl("loess",menu$method))) {
        tuning <- tune_loess(d,seed=seed); span <- tuning$span[tuning$selected]
    }
    w <- if(any(menu$method=="waveica2")) imputation else NULL
    p <- plan_pipelines(d,seed=seed,span=span,coverage=coverage,max_missing=max_missing,
        missing_rule=rule,waveica=w,components=components,cutoff=cutoff)
    if(!is.null(w)&&!p$wave$menu$eligible) {
        ii <- menu$method=="waveica2"
        menu$reason[ii] <- p$wave$menu$reason; menu$eligible[ii] <- FALSE
    }
    menu$state <- "ineligible"; menu$seconds <- NA_real_
    fits <- list(); notes <- list()
    for(i in which(menu$eligible)) {
        id <- menu$id[i]; start <- proc.time()[3]; record <- character()
        f <- tryCatch(withCallingHandlers(with_seed(seed,{
            output <- utils::capture.output(ans <- fit_one(p,menu$method[i],menu$normalization[i],
                imputation,ntree,components,lambda,cutoff))
            ans
        }),warning=function(w){record <<- c(record,conditionMessage(w));invokeRestart("muffleWarning")}),
            error=function(e) conditionMessage(e))
        notes[[id]] <- unique(record)
        menu$seconds[i] <- unname(proc.time()[3]-start)
        if(is.character(f)) { menu$state[i] <- "failed"; menu$reason[i] <- f; next }
        menu$state[i] <- "fitted"; fits[[id]] <- f
    }
    if(is.null(fits$raw)) stop("Raw reference unavailable")
    ids <- names(fits); tr <- p$role=="qc"; ck <- p$role=="check"
    possible <- rep(d$known && any(ck),nrow(d$x))
    for(k in d$batches) possible <- possible & rowSums(is.finite(d$x[,k[tr[k]],drop=FALSE]))>=3 &
        rowSums(is.finite(d$x[,k[ck[k]],drop=FALSE]))>=1
    tech <- vapply(fits,function(f) f$technical,logical(1))
    supported <- vapply(fits,function(f)mean(f$supported),numeric(1))
    avail <- vapply(fits,function(f) if(f$technical) mean(f$supported&possible) else NA_real_,numeric(1))
    # Only predeclared native methods participate in automatic choice.
    core <- ids %in% c("raw","align","linear","loess","linear_align","loess_align","loess_align+pqn")
    if(selection=="qc_adaptive") {
        # Explicit assumption of dilution, opt-in methods only. No biological endpoints.
        if(!isTRUE(d$dilution)||"normalization" %in% d$prior)
            stop("Adaptive normalization needs unnormalized data and a plausible dilution effect")
        targets <- !flags(d,"standard") & !flags(d,"negative")
        if(sum(targets)<3L) stop("Adaptive selection requires at least three non-control features")
        core <- sub("[+].*$","",ids) %in% c("raw","align","linear","loess","linear_align","loess_align",norm_engines)
        admissible <- function(i) mean(fits[[i]]$supported[targets] & possible[targets])
        avail[tech] <- vapply(which(tech),admissible,numeric(1))
    } else targets <- rep(TRUE,nrow(d$x))
    covered <- function(x) mean(x[targets])
    vote <- core & tech & avail>=coverage
    intersect_rows <- function(keep) Reduce("&",lapply(fits[keep],function(f) f$supported),init=possible & targets)
    common <- intersect_rows(vote)
    candidate <- tech & avail>=coverage
    panel <- intersect_rows(candidate)
    scores <- data.frame(id=ids,support=supported,qc_coverage=avail,selector=vote,
        qc_error=NA_real_,se=NA_real_,qc_rsd=NA_real_,shared_error=NA_real_,delta_lo=NA_real_,delta_hi=NA_real_,
        offset=NA_real_,drift_range=NA_real_,shortlist=FALSE,temporary=vapply(fits,function(f) sum(f$temporary_mask),numeric(1)),
        row.names=NULL)
    shared <- matrix(NA_real_,length(ids),length(d$batches),dimnames=list(ids,names(d$batches)))
    if(d$bridge&&any(ck)) for(i in which(candidate)) {
        if(vote[i]&&any(common)) {
            v <- metrics(fits[[i]],p,common)$values
            scores[i,c("qc_error","se")] <- v[c("error","se")]
        }
        if(any(panel)&&covered(panel)>=coverage) {
            r <- metrics(fits[[i]],p,panel); shared[i,] <- r$batch
            scores[i,c("shared_error","qc_rsd","offset","drift_range")] <-
                r$values[c("error","check_rsd","offset","check_range")]
        }
    }
    if(bootstrap>0 && ncol(shared)>1L && all(is.finite(shared["raw",]))) {
        draws <- with_seed(seed,matrix(sample.int(ncol(shared),ncol(shared)*bootstrap,replace=TRUE),ncol=bootstrap))
        for(i in which(candidate)) {
            diff <- shared[i,]-shared["raw",]
            scores[i,c("delta_lo","delta_hi")] <- stats::quantile(colMeans(matrix(diff[draws],ncol=bootstrap)),c(.025,.975))
        }
    }
    status <- if(!d$known||!d$bridge||!any(ck)) "insufficient independent QC evidence" else
        if(length(d$batches)<2L) "single batch" else if(d$confounding=="aliased") "confounded design" else
        if(covered(common)<coverage||sum(vote)<2L||!isTRUE(vote["raw"])||
           (selection=="qc_adaptive"&&sum(common)<3L)) "insufficient common support or alternatives" else "ranked"
    selected <- NA_character_
    if(status=="ranked") {
        i <- which.min(scores$qc_error)
        scores$shortlist <- vote & scores$qc_error<=scores$qc_error[i]+scores$se[i]
        pref <- c("raw","align","linear","loess","linear_align","loess_align","loess_align+pqn")
        if(selection=="qc_adaptive") {
            base <- pref[1:6]
            pref <- c(base,unlist(lapply(norm_engines,function(n) c(n,paste(base[-1],n,sep="+")))))
        }
        selected <- pref[pref %in% ids[scores$shortlist]][1L]
    }
    qc_choice <- selected
    if(!is.na(selected) && global_shift!="unlikely") {
        choice <- menu[menu$id==selected,,drop=FALSE]
        if(choice$normalization!="none"||choice$method %in% norm_engines) {
            status <- "normalization requires review of global biological shifts"
            selected <- NA_character_
        }
    }
    args <- list(methods=methods,normalizations=normalizations,imputation=imputation,max_missing=max_missing,
        rule=rule,seed=seed,span=span,tune=tune,coverage=coverage,ntree=ntree,components=components,
        lambda=lambda,cutoff=cutoff,limit=limit,bootstrap=bootstrap,selection=selection,global_shift=global_shift)
    structure(list(plan=p,menu=menu,fits=fits,notes=notes,scores=scores,selected=selected,qc_choice=qc_choice,status=status,
        tuning=tuning,common=common,panel=panel,by_batch=shared,args=args),class="eoc_suite")
}
print.eoc_suite <- function(x,...) {
    cat("QC choice:",x$qc_choice,"|",x$status,"| selected:",x$selected,"\n")
    print(x$scores,digits=4,row.names=FALSE)
    if(any(x$menu$state!="fitted")) print(x$menu[x$menu$state!="fitted",c("id","reason")])
    invisible(x)
}
# Secondary rankings never alter the technical decision.
rank_suite <- function(result,metric=c("cv","distance_pca","r2_diff"),ids=names(result$fits)) {
    metric <- match.arg(metric); d <- result$plan$design; b <- d$m$type=="sample"
    stopifnot(length(ids)>0,all(ids %in% names(result$fits)))
    group <- factor(d$m$group[b]); batch <- factor(d$m$batch[b])
    keep <- Reduce("&",lapply(result$fits[ids],function(f) f$supported)) &
        rowSums(is.na(d$x[,b,drop=FALSE]))==0 & !flags(d,"standard")
    if(sum(keep)<2L) stop("Insufficient common complete features")
    if(metric!="cv"&&(anyNA(batch)||nlevels(batch)<2)) stop("Need batch labels")
    if(metric!="distance_pca"&&(anyNA(group)||nlevels(group)<2||min(table(group))<2)) stop("Need replicated groups")
    if(metric=="r2_diff"&&d$confounding=="aliased") stop("Cannot separate group and batch")
    raw <- result$fits$raw$log[keep,b,drop=FALSE]
    ratio <- function(y) {
        tryCatch({
            f <- suppressMessages(lme4::lmer(y~group+(1|batch),data=data.frame(y,group,batch)))
            fix <- stats::var(as.numeric(stats::predict(f,re.form=NA)))
            fix/(fix+as.numeric(lme4::VarCorr(f)$batch))
        },error=function(e) NA_real_)
    }
    if(metric=="r2_diff") {
        dep("lme4"); high <- rowmed(raw)>=stats::median(rowmed(raw))
        ref <- apply(raw[high,,drop=FALSE],1,ratio)
    }
    calc <- function(id) {
        y <- result$fits[[id]]$log[keep,b,drop=FALSE]
        if(metric=="cv") return(apply(2^y,1,function(a)
            stats::median(vapply(split(a,group),function(g)stats::sd(g)/mean(g),numeric(1)))))
        if(metric=="distance_pca") {
            pcs <- stats::prcomp(t(y),rank.=2)$x[,1:2,drop=FALSE]
            return(as.numeric(stats::dist(rowsum(pcs,batch)/as.numeric(table(batch)))))
        }
        apply(y[high,,drop=FALSE],1,ratio)-ref
    }
    z <- do.call(cbind,lapply(ids,calc)); good <- rowSums(!is.finite(z))==0L
    if(!any(good)) stop("No common finite comparison")
    val <- apply(z[good,,drop=FALSE],2,stats::median)
    data.frame(id=ids,metric=metric,value=val,rank=rank(if(metric=="r2_diff") -val else val),
               common_features=sum(keep),finite_units=sum(good),row.names=NULL)
}
