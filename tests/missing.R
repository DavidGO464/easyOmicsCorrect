library(easyOmicsCorrect)
s <- example_study(2301,features=14)
m <- s$metadata; a <- which(m$group=="A"); b <- which(m$group=="B")
x <- s$x
x[1,c(a[1:12],b[1:12])] <- NA_real_
x[2,c(a[1:13],b[1:12])] <- NA_real_
x[3,a] <- NA_real_
x[4,1] <- NA_real_
x[5,m$type=="reserve"] <- NA_real_
x[6,m$type=="sample" & m$batch=="b1"] <- NA_real_
x[7,a[1:20]] <- NA_real_
mk <- function(x,m) assess_design(x,m,"linear","synthetic")
d <- mk(x,m)
q <- assess_missingness(d)
g <- assess_missingness(d,rule="any_group")
stopifnot(identical(q$features$screen[1:3],c(TRUE,FALSE,FALSE)),
    g$features$screen[3],!g$features$can_impute[3],g$features$differential_detection[3],
    q$features$qc_missing[4]>0,q$features$missing[4]==0,q$features$qc_missing[5]==0,
    q$features$absent_batch[6],!assess_missingness(d,max_missing=.80)$features$can_impute[6],
    q$features$screen[7],!q$features$can_impute[7],
    !assess_missingness(d,rule="each_group")$features$screen[7])
set.seed(990); old <- .Random.seed
z <- impute_biological(d,"knn_cr")
stopifnot(sum(z$imputed)==24,!any(z$imputed[,m$type!="sample"]),
          identical(z$x[!z$imputed],x[!z$imputed]),identical(old,.Random.seed))
y <- x; y[,m$type!="sample"] <- 2
stopifnot(identical(impute_biological(mk(y,m),"knn_cr")$x[,m$type=="sample"],
     z$x[,m$type=="sample"]))
i <- rev(seq_len(ncol(x)))
stopifnot(identical(impute_biological(mk(x[,i],m),"knn_cr")$x[,i],z$x))
native <- compare_pipelines(plan_pipelines(d))
w <- compare_pipelines(plan_pipelines(d,waveica="knn_cr"))
stopifnot(identical(native$scores,w$scores),!w$wave$summary$eligible,
    grepl("global_order",w$wave$summary$reason),is.null(native$wave))
p <- benchmark_imputation(d,methods="knn_cr",rates=.10)
stopifnot(nrow(p)==3,all(is.finite(p$rmse)),all(p$failure==""),
    identical(p,benchmark_imputation(mk(y,m),methods="knn_cr",rates=.10)),
    identical(old,.Random.seed))
da <- assess_design(x,m,"linear","synthetic",annotations=s$annotations)
dg <- filter_features(da,rule="any_group")
de <- filter_features(da,rule="each_group")
stopifnot(nrow(dg$x)>nrow(de$x),identical(rownames(dg$x),rownames(dg$annotations)),
          identical(dg$x,da$x[dg$filter_log[[1]]$retained,,drop=FALSE]),
          !assess_missingness(dg)$features$can_impute[match(rownames(x)[3],rownames(dg$x))])
