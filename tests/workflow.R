library(easyOmicsCorrect)
s <- example_study(5701,features=16)
m <- s$metadata; b <- m$type=="sample"; q <- !b
make <- function(x=s$x,mt=m) import_omics(x,mt,"id","linear",sample_type="type",
    qc_values="qc",reserve_values="reserve",batch="batch",group="group",
    injection_order="order",pool="pool",dilution=TRUE)
fails <- function(x) inherits(try(x,silent=TRUE),"try-error")
d <- make(mt=m[nrow(m):1,])
stopifnot(identical(d$x,s$x),identical(d$m$id,colnames(d$x)),suggest_mapping(m)["batch"]=="batch")
stopifnot(fails(make(mt=m[-1,])),fails(import_omics(s$x,m,"id","linear",sample_type="type")),
          fails(make(mt=transform(m,id="repeat"))))
s0 <- s$x;s0[1,2] <- 0
stopifnot(fails(make(s0)))
a <- import_omics(t(log10(s$x)),m,"id","log10","samples_in_rows")
stopifnot(isTRUE(all.equal(a$x,log2(s$x))))
a <- import_omics(s$x,m,"id","linear")
stopifnot(is.na(run_suite(a)$selected),sum(available_methods(a)$eligible)==1L)
r <- run_suite(d,c("align","loess","loess_align","linear","linear_align"),c("pqn","median","tic"),tune=TRUE)
stopifnot(nrow(r$menu)==24,all(r$menu$state=="fitted"),!is.na(r$selected))
w <- d; w$x[,m$type=="reserve"] <- 42
v <- run_suite(w,r$args$methods,r$args$normalizations,tune=TRUE)
stopifnot(identical(v$selected,r$selected),identical(v$tuning,r$tuning),
          isTRUE(all.equal(r$scores,v$scores)))
w$x[,r$plan$role=="check"] <- 314
stopifnot(identical(tune_loess(w),r$tuning))
pc <- prepare_analysis(r,"PCA",id="raw",scaling="auto")$x
stopifnot(max(abs(colMeans(pc)))<1e-8,max(abs(apply(pc,2,sd)-1))<1e-8)
stopifnot(identical(prepare_analysis(r,"limma",id="raw")$x,log2(s$x[,b])),
          fails(prepare_analysis(r,"limma",scaling="pareto")))
w <- d;w$m$group[b] <- w$m$batch[b]; w$confounding <- "aliased"
z <- run_suite(w,c("combat","limma","align"))
stopifnot(is.na(z$selected),all(z$menu$state[z$menu$id %in% c("limma","combat")]=="ineligible"))
v <- run_suite(d,c("align","linear"))
dir <- tempfile(); export_suite(v,dir)
source(file.path(dir,"replay.R"),local=new.env(),chdir=TRUE)
unlink(dir,recursive=TRUE)
stopifnot(isTRUE(all.equal(r$fits$raw$x,s$x)),nrow(rank_suite(r,"distance_pca"))==24)
x <- tempfile(fileext=".csv");md <- tempfile(fileext=".tsv")
write.csv(data.frame(feature=rownames(s$x),s$x,check.names=FALSE),x,row.names=FALSE)
write.table(m,md,sep="\t",row.names=FALSE)
stopifnot(isTRUE(all.equal(make(x,md)$x,s$x)))
unlink(c(x,md))

# A declaration of dilution must not be required for linear drift plus alignment.
w <- d;w$dilution <- FALSE
a <- available_methods(w)
stopifnot(a$eligible[a$method=="linear_align"],!a$eligible[a$method=="pqn"])
