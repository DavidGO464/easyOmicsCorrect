qc_engines <- c("loess","linear","align","loess_align","linear_align","qcrfsc","serrf","tiger")
ext_engines <- c("combat","limma","eigenms","ruv_random","waveica","waveica2","nomis")
norm_engines <- c("pqn","median","tic")
flags <- function(d,key) {
    z <- d$annotations[[key]]
    if(is.null(z)) return(rep(FALSE,nrow(d$x)))
    if(!is.logical(z)||anyNA(z)) stop("Control flags must be logical")
    z
}
bio_design <- function(d) {
    m <- d$m[d$m$type=="sample",,drop=FALSE]
    z <- m[,d$covariates,drop=FALSE]
    if(anyNA(m$group)&&!all(is.na(m$group))) stop("Incomplete group annotation")
    if(!anyNA(m$group)&&length(unique(m$group))>1L) z$group <- factor(m$group)
    if(anyNA(z)) stop("Incomplete covariate annotation")
    a <- if(!ncol(z)) matrix(1,nrow(m),1L) else stats::model.matrix(~.,z)
    full <- cbind(a,stats::model.matrix(~factor(batch),m)[,-1,drop=FALSE])
    if(qr(full)$rank<ncol(full)||nrow(full)<=ncol(full)) stop("Aliased terms or no residual degrees of freedom")
    a
}
available_methods <- function(design,seed=31L) {
    d <- design; m <- d$m; b <- m$type=="sample"; tr <- split_anchors(d,seed)=="qc"
    p <- plan_pipelines(d,seed=seed); tab <- p$menu
    ids <- c("raw","align","loess","loess_align","linear_align","linear","qcrfsc","serrf","tiger",ext_engines,norm_engines)
    libs <- c(qcrfsc="randomForest",serrf="randomForest",tiger="TIGERr",combat="sva",
              limma="limma",waveica="WaveICA",waveica2="WaveICA2.0",eigenms="ProteoMM")
    time <- if("global_order" %in% names(m)) m$global_order[b] else m$order[b]
    batch <- d$known && length(unique(m$batch[b]))>1L && min(table(m$batch[b]))>=2
    shared <- d$bridge && all(vapply(d$batches,function(i) sum(tr[i])>=6L,logical(1)))
    check <- function(h) {
        v <- character()
        if(h=="raw") return("")
        if(h %in% names(libs)&&!nzchar(system.file(package=libs[[h]]))) v <- c(v,paste("install",libs[[h]]))
        if(h %in% ids[2:4]) v <- c(v,tab$reason[match(h,ids)])
        if(h=="linear_align") v <- c(v,tab$reason[6])
        if(h=="linear") {
            if(!d$known||!d$ordered||anyNA(d$pools)) v <- c(v,"require order, pool and batch")
            else for(k in d$batches) {
                t <- sort(m$order[k[tr[k]]])
                if(length(t)<3L||any(range(t)!=range(m$order[k]))||max(diff(t))>p$max_gap*diff(t[c(1,length(t))])) {
                    v <- c(v,"insufficient training QC coverage"); break
                }
            }
        }
        if(h %in% c("qcrfsc","serrf","tiger")&&!shared) v <- c(v,"require a shared pool and >=6 training QC per batch")
        if(h %in% c("qcrfsc","serrf")&&!d$ordered) v <- c(v,"missing order")
        if(h=="tiger"&&nrow(d$x)<7) v <- c(v,"TIGER requires >=7 eligible analytes here")
        if(h %in% c("combat","limma","waveica")) {
            if(!batch) v <- c(v,"need >=2 biological batches with replication")
            else v <- c(v,tryCatch({bio_design(d);""},error=function(e) conditionMessage(e)))
        }
        if(h %in% c("waveica","waveica2")&&(sum(b)<12||any(!is.finite(time))||anyDuplicated(time)))
            v <- c(v,"require a unique global sequence and >=12 samples")
        if(h=="eigenms"&&(anyNA(m$group[b])||length(unique(m$group[b]))<2L||min(table(m$group[b]))<2L))
            v <- c(v,"requires replicated biological groups")
        if(h=="ruv_random"&&sum(flags(d,"negative"))<2L) v <- c(v,"declare negative control analytes")
        if(h=="nomis"&&sum(flags(d,"standard"))<2L) v <- c(v,"declare multiple internal standards")
        if(h %in% norm_engines&&!d$dilution) v <- c(v,"confirm dilution assumption")
        if((h %in% c(norm_engines,"nomis")&&"normalization" %in% d$prior)||
           (h %in% c(qc_engines,ext_engines)&&h!="nomis"&&any(c("batch","drift") %in% d$prior)))
              v <- c(v,"prior correction declared; review original matrix")
        if(h %in% c("eigenms","waveica","waveica2","ruv_random")&&d$confounding=="aliased") v <- c(v,"group and batch confounded")
        paste(unique(v[nzchar(v)]),collapse=" / ")
    }
    why <- vapply(ids,check,character(1))
    data.frame(method=ids,package=ifelse(ids %in% names(libs),libs[ids],"base R"),eligible=!nzchar(why),
        reason=why,scope=ifelse(ids %in% c("raw",qc_engines),"technical","exploratory"),row.names=NULL)
}
generate_pipelines <- function(design,methods=NULL,normalizations="none",limit=50L,seed=31L) {
    a <- available_methods(design,seed=seed); good <- a$method[a$eligible]
    if(is.null(methods)) methods <- setdiff(good,norm_engines)
    if(!all(methods %in% c(a$method,"loess_combat","loess_limma"))||
       !all(normalizations %in% c("none",norm_engines))) stop("Unknown method")
    a1 <- unique(c("raw",methods))
    g <- expand.grid(method=a1,normalization=unique(c("none",normalizations)),stringsAsFactors=FALSE)
    g <- g[g$normalization=="none"|!g$method %in% c(norm_engines,"nomis"),,drop=FALSE]
    g$id <- ifelse(g$normalization=="none",g$method,ifelse(g$method=="raw",g$normalization,paste(g$method,g$normalization,sep="+")))
    g <- g[!duplicated(g$id),,drop=FALSE]
    g$reason <- vapply(seq_len(nrow(g)),function(i){
        h <- g$method[i]
        keys <- c(if(h %in% c("loess_combat","loess_limma")) strsplit(h,"_")[[1]] else h,g$normalization[i])
        paste(a$reason[a$method %in% keys & !a$eligible],collapse=" / ")
    },character(1))
    g$eligible <- !nzchar(g$reason)
    if(nrow(g)>limit) stop("Reduce candidates or increase limit explicitly")
    g
}
tune_loess <- function(design,spans=c(.65,.8,1),seed=31L) {
    stopifnot(is.numeric(spans),length(spans)>0,all(spans>=.65&spans<=1))
    d <- design; m <- d$m; z <- aslog(d)
    tr <- split_anchors(d,seed)=="qc"
    if(!d$known||!d$ordered) stop("Need batches and order")
    rows <- list()
    for(b in d$batches) {
        j <- b[tr[b]]; j <- j[order(m$order[j])]
        if(length(j)<9) stop("Need >=9 training QC per batch for internal tuning")
        for(i in seq_len(nrow(z))) {
            k <- j[is.finite(z[i,j])]
            if(length(k)<9) next
            t <- m$order[k]; y <- z[i,k]
            for(test in seq(2,length(k)-1,by=3)) {
                err <- vapply(spans,function(s) tryCatch({
                    fit <- stats::loess(y~t,data=data.frame(y=y[-test],t=t[-test]),degree=1,
                      family="symmetric",span=s,control=stats::loess.control(surface="direct",statistics="none"))
                    abs(as.numeric(stats::predict(fit,data.frame(t=t[test])))-y[test])
                },error=function(e) NA_real_,warning=function(w) NA_real_),numeric(1))
                if(all(is.finite(err))) rows[[length(rows)+1L]] <- err
            }
        }
    }
    if(!length(rows)) stop("No common internal validation predictions")
    loss <- apply(do.call(rbind,rows),2,stats::median)
    data.frame(span=spans,mae=loss,n=length(rows),selected=seq_along(spans)==which.min(loss))
}
