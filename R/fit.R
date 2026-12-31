# The cache is local to a single plan, split, and comparison.
rowmed <- function(x) apply(x,1L,stats::median,na.rm=TRUE)
engine <- function(p) {
    d <- p$design; m <- d$m; tr <- p$role=="qc"; batches <- d$batches
    x <- d$x; y <- if(d$scale=="linear") log2(x) else x
    memo <- new.env(parent=emptyenv())
    function(id) {
        cfg <- p$menu[p$menu$id==id,,drop=FALSE]
        if(nrow(cfg)!=1 || !cfg$eligible) stop("Unplanned or ineligible workflow ",id)
        key <- cfg$drift
        if(is.null(memo[[key]])) {
            z <- y; reason <- rep("",nrow(y))
            if(key!="none") for(i in batches) {
                a <- i[tr[i]]; a <- a[order(m$order[a])]
                time <- m$order[i]
                for(j in which(reason=="")) {
                    ok <- a[is.finite(y[j,a])]
                    t <- m$order[ok]; v <- y[j,ok]
                    if(length(t)<if(key=="linear") 3L else 8L) {
                        reason[j] <- "few observed anchors"; next
                    }
                    if(any(range(t)!=range(time)) || max(diff(t))>p$max_gap*diff(range(t))) {
                        reason[j] <- "unbracketed or QC gap"; next
                    }
                    if(diff(range(v))<1e-12) next
                    pred <- tryCatch({
                        if(key=="linear") {
                            mean(v)+(time-mean(t))*sum((t-mean(t))*(v-mean(v)))/sum((t-mean(t))^2)
                        } else {
                            model <- stats::loess(v~t,span=p$span,degree=1,family="symmetric",
                                control=stats::loess.control(surface="direct",statistics="none"))
                            stats::predict(model,data.frame(t=time))
                        }
                    },warning=function(e) conditionMessage(e),error=function(e) conditionMessage(e))
                    if(is.character(pred) || any(!is.finite(pred))) {
                        reason[j] <- if(is.character(pred)) pred else "unstable fit"; next
                    }
                    z[j,i] <- y[j,i]-pred+stats::median(pred[match(ok,i)])
                }
            }
            memo[[key]] <- list(z=z,reason=reason)
        }
        z <- memo[[key]]$z; reason <- memo[[key]]$reason
        if(cfg$align) {
            k <- paste0(key,"_aligned")
            if(is.null(memo[[k]])) {
                centers <- do.call(cbind,lapply(batches,function(i) {
                    w <- z[,i[tr[i]],drop=FALSE]
                    a <- rowmed(w); a[rowSums(is.finite(w))<3] <- NA_real_; a
                }))
                target <- rowmed(centers)
                reason[reason=="" & !is.finite(rowSums(centers))] <- "missing batch center"
                for(b in seq_along(batches)) {
                    i <- batches[[b]]
                    z[,i] <- z[,i]+(target-centers[,b])
                }
                memo[[k]] <- list(z=z,reason=reason)
            }
            z <- memo[[k]]$z; reason <- memo[[k]]$reason
        }
        factors <- stats::setNames(rep(1,ncol(z)),colnames(z))
        if(cfg$pqn) {
            st <- flags(d,"standard")
            reason[st] <- "internal standard"
            keep <- reason==""
            if(sum(keep)<3L) stop("PQN needs at least three supported features")
            zz <- 2^z[keep,,drop=FALSE]
            reference <- rowmed(zz[,tr,drop=FALSE])
            ratios <- zz/reference
            factors <- apply(ratios,2L,stats::median,na.rm=TRUE)
            bad <- colSums(is.finite(ratios))<max(3,ceiling(sum(keep)/2)) |
                !is.finite(factors) | factors<=0
            factors[bad] <- NA_real_
            z <- sweep(z,2L,log2(factors),"-")
            # Unscorable injections keep their original values and an NA factor.
            z[,bad] <- y[,bad,drop=FALSE]
        }
        ok <- reason==""
        z[!ok,] <- y[!ok,,drop=FALSE]
        out <- if(id=="P0") x else if(d$scale=="linear") 2^z else z
        out[,is.na(factors)] <- x[,is.na(factors),drop=FALSE]
        out[!ok,] <- x[!ok,,drop=FALSE]
        if(any(is.infinite(out)) || (d$scale=="linear" && any(out<=0,na.rm=TRUE)))
            stop("Output outside supported numerical scale")
        list(x=out,log=z,supported=ok,reason=reason,factors=factors)
    }
}
correct_pipeline <- function(plan,id,refit=FALSE) {
    if(refit) plan$role[plan$role=="check"] <- "qc"
    engine(plan)(id)
}
