library(easyOmicsCorrect)
s <- example_study(9813,"combined",12)
m <- s$metadata
# A large gap depends on which interior anchor is held out.
m$type <- ifelse(m$order %in% c(1:9,24,40,56),"qc","sample")
m$pool <- ifelse(m$type=="qc","one",NA_character_)
m$group <- NA_character_
d <- assess_design(s$x,m,"linear","seed-specific coverage")
elig <- vapply(1:5,function(seed){
    p <- plan_pipelines(d,seed=seed)
    a <- available_methods(d,seed=seed)
    g <- generate_pipelines(d,methods="linear",seed=seed)
    ok <- p$menu$eligible[p$menu$id=="P2"]
    stopifnot(identical(unname(a$eligible[a$method=="loess"]),ok),
        identical(unname(g$eligible[g$method=="linear"]),ok))
    ok
},logical(1))
stopifnot(length(unique(elig))==2L)
for(seed in c(which(elig)[1],which(!elig)[1])){
    f <- run_suite(d,methods="linear",seed=seed,bootstrap=0)
    stopifnot(("linear" %in% names(f$fits))==elig[seed])
}
d$prior <- "imputation"
stopifnot(inherits(try(plan_pipelines(d),silent=TRUE),"try-error"))
# Check both normalization paths against a linear-scale reference, including
# an even number of training controls and a standard that must be excluded.
m <- s$metadata
a <- s$annotations
a$standard <- seq_len(nrow(a))==1L
j <- which(m$type=="qc")[5]
m$type[j] <- "reserve"
d <- assess_design(s$x,m,"linear","PQN agreement",TRUE,a)
p <- plan_pipelines(d)
stopifnot(sum(p$role=="qc")%%2==0)
z <- correct_pipeline(p,"P3")$x[-1,,drop=FALSE]
q <- p$role=="qc"
expected <- apply(z/apply(z[,q],1,median),2,median)
u <- correct_pipeline(p,"P4")
v <- run_suite(d,"loess_align","pqn",bootstrap=0)$fits[["loess_align+pqn"]]
stopifnot(!is.null(v),!u$supported[1],identical(u$x[1,],s$x[1,]),
   max(abs(u$factors-expected))<1e-9,isTRUE(all.equal(u$x,v$x,tolerance=1e-9)))
# Held-out values cannot change the trained correction on the other injections.
d2 <- d
d2$x[,p$role=="check"] <- d2$x[,p$role=="check"]*100
w <- correct_pipeline(plan_pipelines(d2),"P4")
stopifnot(identical(w$x[,p$role!="check"],u$x[,p$role!="check"]))

