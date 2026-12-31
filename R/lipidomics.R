# Optional S4 bridge. All parsing and naming decisions belong to easyLipidomics.
lipid_input <- function(object,measure) {
    dep("SummarizedExperiment"); dep("S4Vectors")
    if(!inherits(object,"LipidomicsExperiment")) stop("Expected an easyLipidomics LipidomicsExperiment")
    methods::validObject(object)
    meta <- S4Vectors::metadata(object)
    if(length(meta$unverified)) stop("Verify scale and normalization in easyLipidomics first")
    if(!isTRUE(meta$summarized)) stop("Summarize transitions in easyLipidomics first")
    a <- SummarizedExperiment::assays(object)
    if(length(measure)!=1L || !is.character(measure) || !measure %in% names(a) ||
       anyDuplicated(names(a))) stop("Use a unique assay name")
    state <- S4Vectors::mcols(a)
    flag <- function(key) {
        x <- state[[key]][match(measure,names(a))]
        if(!is.logical(x)||length(x)!=1L||is.na(x)) stop("Verify assay flag in easyLipidomics: ",key)
        x
    }
    list(x=as.matrix(a[[measure]]),rd=SummarizedExperiment::rowData(object),
         cd=SummarizedExperiment::colData(object),meta=meta,
         logged=flag("logged"),normalized=flag("normalized"))
}
lipid_column <- function(a,keys,default) {
    keys <- intersect(keys,names(a))
    if(!length(keys)) return(rep(default,nrow(a)))
    a[[keys[1L]]]
}
from_lipidomics <- function(object,measure="Area",sample_type=NULL,qc_values=character(),
     study_values=NULL,reserve_values=character(),exclude_values=character(),
     batch=NULL,injection_order=NULL,global_order=NULL,group=NULL,pool=NULL,
     common_pool=FALSE,subject=NULL,covariates=NULL,negative_controls=character(),
     zeros="error",dilution=FALSE,single_run=FALSE,all_biological=FALSE,prior=character()) {
    v <- lipid_input(object,measure)
    if(is.null(sample_type)!=isTRUE(all_biological))
        stop("Map sample_type, or explicitly set all_biological=TRUE for a biological-only assay")
    if(!is.null(group)&&isTRUE(all_biological) &&
       any(tolower(trimws(as.character(v$cd[[group]]))) %in% c("qc","pool","pooled qc","blank","reserve")))
        stop("Map control samples with sample_type")
    if(v$logged && zeros!="error") stop("Log2 zero is an observation, not a missing value")
    md <- as.data.frame(v$cd,optional=TRUE)
    if(anyDuplicated(names(md))||".eoc_id" %in% names(md)) stop("Ambiguous sample metadata")
    md$.eoc_id <- colnames(v$x)
    if(!is.null(sample_type) && is.null(study_values)) {
        roles <- as.character(md[[sample_type]])
        study_values <- intersect(unique(roles),c("sample","study","Study","Sample","Biological"))
    }
    rd <- v$rd
    st <- rd[["istd"]]
    if(!is.logical(st)||anyNA(st)) stop("Verify logical istd flags in rowData")
    scalar <- function(keys) suppressWarnings(as.numeric(as.character(lipid_column(rd,keys,NA_real_))))
    a <- data.frame(feature=rownames(v$x),class=as.character(rd[["Class"]]),
        molecule=as.character(rd[["Molecule"]]),standard=st,
        carbon=scalar(c("total_carbons","total_cl")),
        double_bonds=scalar(c("db_shorthand","total_double_bonds","total_cs")),
        status=as.character(lipid_column(rd,"status",NA_character_)),
        overlap=lipid_column(rd,"possible_overlap",FALSE) %in% TRUE,
        conflict=lipid_column(rd,"class_conflict",FALSE) %in% TRUE |
                 lipid_column(rd,"requires_review",FALSE) %in% TRUE |
                 lipid_column(rd,"standard_duplicate",FALSE) %in% TRUE,
        stringsAsFactors=FALSE)
    history <- v$meta$processing
    hits <- function(ops) any(vapply(history,function(h) identical(h$measure,measure) &&
            isTRUE(h$operation %in% ops),logical(1)))
    old <- v$meta$easyOmicsCorrect[[measure]]
    if(!is.null(old) && (any(!old$supported)||any(old$roles=="exclude")||!isTRUE(old$technical)))
        stop("Partially scoped assay. Start from its original measure")
    prior <- unique(c(prior,old$prior,
        if(v$normalized || hits(c("PQN","ISTD","normalize_istd"))) "normalization",
        if(hits("impute")) "imputation"))
    d <- import_omics(v$x,md,".eoc_id",if(v$logged)"log2" else "linear",
        sample_type=sample_type,qc_values=qc_values,study_values=study_values,
        reserve_values=reserve_values,exclude_values=exclude_values,batch=batch,
        injection_order=injection_order,global_order=global_order,group=group,pool=pool,
        common_pool=common_pool,subject=subject,covariates=covariates,feature_metadata=a,
        negative_controls=negative_controls,zeros=zeros,dilution=dilution,single_run=single_run,
        prior=prior,history=paste("easyLipidomics",measure,paste(prior,collapse=" ")))
    if(any(d$m$type!="sample") && "imputation" %in% prior)
        stop("Prior imputation with controls present. Select original measurements")
    d$lipid_source <- list(measure=measure,snapshot=v)
    d
}

to_lipidomics <- function(result,object,assay_name="Area_corrected",id=NULL,
    transformation=c("original","log2","linear"),imputation="none",reason=NULL) {
    transformation <- match.arg(transformation)
    if(!inherits(result,"eoc_suite")) stop("Supply run_suite output")
    d <- result$plan$design; source <- d$lipid_source
    if(is.null(source)) stop("Use from_lipidomics for this round trip")
    v <- lipid_input(object,source$measure)
    if(!identical(v,source$snapshot)) stop("Source assay or metadata changed. Re-import before correcting")
    a <- SummarizedExperiment::assays(object)
    if(!is.character(assay_name)||length(assay_name)!=1L||is.na(assay_name)||
       !nzchar(trimws(assay_name))||assay_name %in% names(a)) stop("Provide a new nonempty assay name")
    if(is.null(id)) id <- result$selected
    if(length(id)!=1L||!is.character(id)||is.na(id)||!id %in% names(result$fits))
        stop("No automatic choice. Specify a fitted id and reason")
    if(!identical(id,result$selected)&&(!is.character(reason)||length(reason)!=1L||
       is.na(reason)||!nzchar(trimws(reason)))) stop("Document the manual choice in reason")
    f <- result$fits[[id]]
    if(!identical(dimnames(f$x),dimnames(d$x))||!identical(colnames(d$x),d$m$id))
        stop("Fit IDs do not match design")
    ok <- f$supported
    bio <- d$m$type=="sample"
    use <- if(f$technical) is.finite(f$factors) else bio
    target <- if(transformation=="original") d$scale else transformation
    y <- f$x
    mask <- f$temporary_mask & FALSE
    if(!identical(imputation,"none")) {
        if("imputation" %in% d$prior) stop("Already imputed")
        eligible <- ok & !flags(d,"standard") & !flags(d,"negative")
        z <- d; z$x <- y[eligible,,drop=FALSE]
        z$annotations <- d$annotations[eligible,,drop=FALSE]
        if(!nrow(z$x)) stop("No eligible biological features")
        r <- impute_biological(z,imputation,result$args$max_missing,result$args$rule,seed=result$args$seed)
        y[eligible,] <- r$x; mask[eligible,] <- r$imputed
    }
    if(any(mask[,!bio]) || any(f$temporary_mask[,!bio]) ||
       !identical(is.na(y[,!bio,drop=FALSE]),is.na(d$x[,!bio,drop=FALSE])))
        stop("Control missingness changed")
    if(target!=d$scale) y <- if(target=="log2") log2(y) else 2^y
    if(any(is.infinite(y))||any(is.nan(y))||(target=="linear"&&any(y<=0,na.rm=TRUE)))
        stop("Invalid transformation")
    # Keep the parent rectangle, without mixing uncorrected values into the new assay.
    extended <- function(value) matrix(value,nrow(v$x),ncol(v$x),dimnames=dimnames(v$x))
    out <- extended(NA_real_)
    out[rownames(y)[ok],colnames(y)[use]] <- y[ok,use,drop=FALSE]
    expand_mask <- function(m) {
        ans <- extended(FALSE); ans[rownames(y),colnames(y)] <- m; ans
    }
    roles <- stats::setNames(rep("exclude",ncol(out)),colnames(out))
    roles[d$m$id] <- result$plan$role
    supported <- stats::setNames(rep(FALSE,nrow(out)),rownames(out))
    supported[rownames(y)] <- ok
    row <- result$menu[result$menu$id==id,,drop=FALSE]
    norm <- row$normalization!="none" || row$method %in% c(norm_engines,"nomis")
    stages <- unique(c(d$prior,if(norm)"normalization",if(any(mask))"imputation",
        if(row$method %in% setdiff(c(qc_engines,"loess_combat","loess_limma"),"align"))"drift",
        if(row$method %in% c("align","loess_align","linear_align","loess_combat","loess_limma",
           "qcrfsc","serrf","tiger",setdiff(ext_engines,"nomis")))"batch"))
    state <- S4Vectors::mcols(a)
    a[[assay_name]] <- out
    more <- state[NA_integer_,,drop=FALSE]
    more$logged <- target=="log2"; more$normalized <- "normalization" %in% stages
    state <- rbind(state,more); rownames(state) <- names(a)
    S4Vectors::mcols(a) <- state
    SummarizedExperiment::assays(object) <- a
    version <- as.character(utils::packageVersion("easyOmicsCorrect"))
    meta <- v$meta
    meta$easyOmicsCorrect[[assay_name]] <- list(version=version,measure=source$measure,
        id=id,selected=result$selected,qc_choice=result$qc_choice,decision=result$status,reason=reason,scale=target,
        normalized=more$normalized,prior=stages,technical=f$technical,
        roles=roles,supported=supported,reasons=stats::setNames(f$reason,rownames(y)),
        imputed=expand_mask(mask),temporary=expand_mask(f$temporary_mask),
        final_imputation=imputation,args=result$args,source_mapping=d$mapping,
        factors=f$factors,menu=result$menu,scores=result$scores)
    meta$processing <- c(meta$processing,list(list(operation="easyOmicsCorrect",measure=assay_name,
        method=id,samples=colnames(y)[use],feature_count=sum(ok),version=version)))
    S4Vectors::metadata(object) <- meta
    methods::validObject(object)
    object
}
