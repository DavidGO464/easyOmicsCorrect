library(easyOmicsCorrect)
fail <- function(expr) inherits(try(expr,silent=TRUE),"try-error")
s <- example_study(4711,"combined",16)
a <- data.frame(class=rep(c("PC","PE"),each=8),carbon=rep(30:37,2),
                double_bonds=rep(0:3,4),standard=c(rep(FALSE,15),TRUE),
                row.names=rownames(s$x))
m <- s$metadata
q <- m$type=="qc"; b <- m$type=="sample"
# Strong multiplicative dilution, exactly proportional QC rows.
x <- s$x
x[,q] <- outer(1:16,2^rep(c(-1,1,0),length.out=sum(q)))
d <- assess_design(x,m,"linear","adaptive test",TRUE,a)
r <- run_suite(d,methods="raw",normalizations="pqn",selection="qc_adaptive")
stopifnot(r$qc_choice=="pqn",is.na(r$selected),!r$common[16],fail(prepare_analysis(r)))
u <- run_suite(d,methods="raw",normalizations="pqn",selection="qc_adaptive",global_shift="unlikely")
stopifnot(u$selected=="pqn",identical(u$scores,r$scores))
v <- d; v$m$group[b] <- rev(v$m$group[b]); v$x[,m$type=="reserve"] <- 500
w <- run_suite(v,methods="raw",normalizations="pqn",selection="qc_adaptive")
stopifnot(identical(r$scores,w$scores),identical(r$qc_choice,w$qc_choice))
v <- d; v$dilution <- FALSE
stopifnot(fail(run_suite(v,selection="qc_adaptive")))
v <- d; v$prior <- "normalization"
stopifnot(fail(run_suite(v,selection="qc_adaptive")),!plan_pipelines(v)$menu$eligible[5])
di <- lipid_diagnostics(r,block=2)
di2 <- lipid_diagnostics(r,block=50)
stopifnot(isTRUE(all.equal(di,di2)),nrow(di$standards)==2,
          all(di$classes$check_n==9),all(di$classes$all_qc_n==42),
          all(di$classes$check_rsd_after[di$classes$id=="pqn"]<1e-8),
          all(di$correlations$mean_abs_delta_r[di$correlations$id=="raw"]==0),
          nrow(di$structure)>0)
none <- assess_design(s$x[,b],m[b,],"linear","without controls",TRUE,a)
stopifnot(is.na(run_suite(none,"raw","pqn",selection="qc_adaptive")$qc_choice))
x[1,which(q)[1]] <- NA_real_
tic <- run_suite(assess_design(x,m,"linear","incomplete TIC",TRUE,a),"raw","tic")
stopifnot(tic$menu$state[tic$menu$id=="tic"]=="failed")
