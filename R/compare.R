# Absolute log errors are measured against a common training reference.
metrics <- function(fit,p,ok) {
    y <- fit$log[ok,,drop=FALSE]; r <- p$role; m <- p$design$m
    bs <- p$design$batches
    target <- rowmed(y[,r=="qc",drop=FALSE])
    errors <- offsets <- trends <- numeric(length(bs))
    slopes <- curvature <- rep(NA_real_,length(bs))
    for(b in seq_along(bs)) {
        i <- bs[[b]]; v <- i[r[i]=="check"]
        a <- y[,v,drop=FALSE]-target
        errors[b] <- stats::median(rowmed(abs(a)),na.rm=TRUE)
        offsets[b] <- stats::median(abs(rowmed(a)),na.rm=TRUE)
        trends[b] <- NA_real_
        if(p$design$ordered && length(v)>=3) {
            a <- a[,order(m$order[v]),drop=FALSE]
            time <- sort(m$order[v])
            t <- (time-time[1])/diff(range(time))
            h <- a[,1L]; last <- a[,ncol(a)]
            slopes[b] <- stats::median(abs(last-h),na.rm=TRUE)
            deviations <- abs(a-h-outer(last-h,t))
            curvature[b] <- stats::median(rowmed(deviations[,2:(ncol(a)-1),drop=FALSE]),na.rm=TRUE)
            trends[b] <- stats::median(apply(a,1L,function(x)
                if(all(is.finite(x))) diff(range(x)) else NA_real_),na.rm=TRUE)
        }
    }
    cv <- function(t) {
        if(sum(t)<2L) return(NA_real_)
        a <- 2^y[,t,drop=FALSE]
        stats::median(apply(a,1L,stats::sd,na.rm=TRUE)/rowMeans(a,na.rm=TRUE),na.rm=TRUE)
    }
    list(batch=errors,values=c(error=mean(errors),se=stats::sd(errors)/sqrt(length(bs)),
         offset=mean(offsets),check_range=if(all(is.finite(trends))) mean(trends) else NA_real_,
         end_change=mean(slopes),curvature=mean(curvature),check_rsd=cv(r=="check"),train_rsd=cv(r=="qc")))
}
compare_pipelines <- function(plan) {
    stopifnot(inherits(plan,"eoc_plan"))
    d <- plan$design; role <- plan$role; menu <- plan$menu
    ids <- menu$id[menu$eligible]; run <- engine(plan)
    fits <- lapply(ids,function(id) tryCatch(run(id),error=function(e) conditionMessage(e)))
    names(fits) <- ids
    failed <- vapply(fits,is.character,logical(1))
    failures <- unlist(fits[failed])
    fits <- fits[!failed]; ids <- names(fits)
    q <- role=="check"; tr <- role=="qc"; bs <- d$batches
    support <- lapply(fits,function(z) z$supported)
    available <- rep(d$known && any(q),nrow(d$x))
    for(i in bs) {
        available <- available & rowSums(is.finite(d$x[,i[tr[i]],drop=FALSE]))>=3 &
                    rowSums(is.finite(d$x[,i[q[i]],drop=FALSE]))>=1
    }
    cov <- vapply(support,function(v) mean(v & available),numeric(1))
    good <- cov>=plan$coverage & vapply(fits,function(f)
        all(is.finite(f$factors[role!="reserve"])),logical(1))
    common <- Reduce("&",support[good],init=available)
    status <- if(!d$known || !any(q) || anyNA(d$pools)) "insufficient QC evidence" else
        if(length(bs)<2L) "single batch: no independent batch SE" else
        if(!d$bridge) "QC pools differ across batches" else
        if(d$confounding=="aliased") "group and batch aliased" else
        if(mean(common)<plan$coverage) "insufficient common coverage" else
        if(sum(good)<2L) "no supported alternative" else "ranked"
    scores <- data.frame(id=ids,coverage=unname(cov),usable=unname(good),
       error=NA_real_,se=NA_real_,offset=NA_real_,check_range=NA_real_,end_change=NA_real_,curvature=NA_real_,check_rsd=NA_real_,
       train_rsd=NA_real_,own_error=NA_real_,shortlist=FALSE,pareto=FALSE)
    by_batch <- matrix(NA_real_,length(ids),length(bs),dimnames=list(ids,names(bs)))
    selected <- NA_character_
    if(d$bridge && any(q) && any(available)) for(j in seq_along(ids)) {
        own <- available & support[[j]]
        if(!any(own)) next
        a <- metrics(fits[[j]],plan,own)
        scores$own_error[j] <- a$values["error"]
        if(!good[j] || !any(common)) next
        u <- if(identical(own,common)) a else metrics(fits[[j]],plan,common)
        scores[j,names(u$values)] <- as.list(u$values)
        by_batch[j,] <- u$batch
    }
    if(status=="ranked") {
        k <- which.min(scores$error)
        scores$shortlist <- scores$usable & scores$error<=scores$error[k]+scores$se[k]
        t <- menu[match(ids,menu$id),]
        stages <- (t$drift!="none")+t$align+t$pqn
        cost <- match(t$drift,c("none","linear","loess"))
        selected <- ids[order(!scores$shortlist,stages,cost,ids)[1]]
        for(j in which(good)) {
            a <- scores$error[good]; b <- scores$offset[good]
            scores$pareto[j] <- !any(a<=scores$error[j] & b<=scores$offset[j] &
                (a<scores$error[j] | b<scores$offset[j]))
        }
    }
    if(identical(selected,"P4")) {
        selected <- NA_character_
        status <- "P4 requires review of global biological shifts"
    }
    structure(list(plan=plan,scores=scores,selected=selected,status=status,
        by_batch=by_batch,common=common,failures=failures,fits=fits,wave=wave_runs(plan)),class="eoc_result")
}
select_pipeline <- function(result,id=NULL,reason=NULL) {
    if(is.null(id)) return(result$selected)
    if(length(id)!=1 || !id %in% names(result$fits) || !is.character(reason) ||
        length(reason)!=1 || is.na(reason) || !nzchar(trimws(reason)))
        stop("Choose a fitted pipeline and give an override reason")
    id
}
print.eoc_result <- function(x,...) {
    cat("Technical comparison:",x$status," | Selected:",x$selected,"\n")
    print(x$scores,digits=4,row.names=FALSE)
    if(length(x$failures)) print(x$failures)
    if(!is.null(x$wave)) print(x$wave$summary,row.names=FALSE)
    invisible(x)
}
plot.eoc_result <- function(x,...) {
    a <- x$scores[is.finite(x$scores$error),,drop=FALSE]
    if(!nrow(a)) { graphics::plot.new(); graphics::title(main=x$status);return(invisible(x)) }
    graphics::plot(a$error,a$offset,pch=19,col=ifelse(a$pareto,"#00796B","#64748B"),
         xlab="Held-out QC error (log2)",ylab="Absolute offset (log2)",
         xlim=c(0,max(0.01,1.2*a$error)),ylim=c(0,max(0.01,1.15*a$offset)),
         main="Technical trade-offs | lower is better",...)
    graphics::text(a$error,a$offset,labels=a$id,pos=4,cex=.8)
    invisible(x)
}
