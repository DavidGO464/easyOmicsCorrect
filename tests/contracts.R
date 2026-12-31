library(easyOmicsCorrect)
s <- example_study(1031,"combined",16)
m <- s$metadata; x <- s$x
design <- function(a=x,u=m,flag=TRUE) assess_design(a,u,"linear","test input",flag,s$annotations)
fails <- function(call) inherits(try(force(call),silent=TRUE),"try-error")
d <- design()
p <- plan_pipelines(d)
r <- compare_pipelines(p)
stopifnot(identical(r$fits$P0$x,x),r$status=="ranked",length(r$fits)==6,
  all(p$training==11),all(p$role[m$type=="reserve"]=="reserve"),
  sum(p$role=="check")==9,all(r$common),any(r$scores$shortlist),any(r$scores$pareto))
b <- m; b$id[2] <- b$id[1]; stopifnot(fails(design(u=b)))
b <- m; b$id[1] <- "extra"; stopifnot(fails(design(u=b)))
b <- m; b$order[1] <- 2L; stopifnot(fails(design(u=b)))
a <- x; a[1,1] <- 0; stopifnot(fails(design(a)))
stopifnot(fails(plan_pipelines(d,limit=2)),fails(plan_pipelines(d,drift="bad")),
          fails(select_pipeline(r,"P1")),select_pipeline(r,"P1","sensitivity")=="P1")
b <- m; b$pool[b$batch=="b1" & b$type=="qc"] <- "different"
pd <- plan_pipelines(design(u=b))
stopifnot(!pd$menu$eligible[2],pd$menu$eligible[3],is.na(compare_pipelines(pd)$selected))
b <- m; b$order <- NULL; pu <- plan_pipelines(design(u=b))
stopifnot(identical(which(pu$menu$eligible),1:2))
b$batch <- NULL; ru <- compare_pipelines(plan_pipelines(design(u=b)))
stopifnot(is.na(ru$selected),!any(ru$common),identical(names(ru$fits),"P0"))
ii <- m$type=="sample"; pn <- plan_pipelines(design(x[,ii],m[ii,]))
stopifnot(sum(pn$menu$eligible)==1,is.na(compare_pipelines(pn)$selected))
ii <- m$batch=="b1"; single <- plan_pipelines(design(x[,ii],m[ii,]))
stopifnot(is.na(compare_pipelines(single)$selected),single$menu$eligible[3])
b <- m; b$group <- b$batch
stopifnot(design(u=b)$confounding=="aliased",is.na(compare_pipelines(plan_pipelines(design(u=b)))$selected))
b <- m; b$group[b$batch=="b1"] <- "A"
stopifnot(design(u=b)$confounding=="partial overlap")
b <- m; b$type[b$type=="qc" & b$order>30] <- "reserve"
stopifnot(!plan_pipelines(design(u=b))$menu$eligible[3])
b <- m; b$type[b$type=="qc" & b$order==1] <- "reserve"
stopifnot(grepl("bracketing",plan_pipelines(design(u=b))$menu$reason[3]))
a <- x; a[,] <- rep(2^rep(c(0,1,2),each=56),each=nrow(x))
z <- correct_pipeline(plan_pipelines(design(a)),"P1")
stopifnot(all(z$x==2))
a[,] <- 1; stopifnot(compare_pipelines(plan_pipelines(design(a)))$selected=="P0")
set.seed(17); i <- sample(nrow(m))
rp <- compare_pipelines(plan_pipelines(design(x[,i],m[sample(nrow(m)),])))
stopifnot(identical(rp$plan$role,p$role[i]),isTRUE(all.equal(r$scores,rp$scores)),
          isTRUE(all.equal(rp$fits$P3$x[,order(i)],r$fits$P3$x)))
a <- x; h <- m$type=="reserve"; a[,h] <- a[,h]*5000; a[1:15,which(h)[1]] <- NA_real_
rs <- compare_pipelines(plan_pipelines(design(a)))
stopifnot(identical(r$scores,rs$scores),identical(r$selected,rs$selected),
    identical(rs$fits$P4$x[,!h],r$fits$P4$x[,!h]),identical(is.na(rs$fits$P4$x),is.na(a)))
b <- m; ii <- m$type=="sample"; b$group[ii] <- sample(b$group[ii])
stopifnot(identical(compare_pipelines(plan_pipelines(design(u=b)))$scores,r$scores))
a <- x; a[1,1] <- NA_real_; rn <- compare_pipelines(plan_pipelines(design(a)))
stopifnot(!rn$fits$P3$supported[1],identical(rn$fits$P3$x[1,],a[1,]),
  all(vapply(rn$fits,function(v) identical(is.na(v$x),is.na(a)),logical(1))))
man <- plan_pipelines(d,"manual","P3")
custom <- plan_pipelines(d,"custom",drift=c("none","loess"),pqn=FALSE)
stopifnot(identical(custom$menu$id,paste0("P",0:3)),
  identical(correct_pipeline(man,"P3"),r$fits$P3),
  identical(compare_pipelines(custom)$fits$P3,r$fits$P3),
  !plan_pipelines(design(flag=FALSE))$menu$eligible[5],
  !identical(correct_pipeline(man,"P3",TRUE),r$fits$P3))
lg <- assess_design(log2(x),m,"log2","test",TRUE)
stopifnot(isTRUE(all.equal(correct_pipeline(plan_pipelines(lg),"P4")$x,r$fits$P4$log)))
a <- x; a[,p$role=="check"] <- 2*a[,p$role=="check"]
for(id in names(r$fits)) stopifnot(identical(correct_pipeline(plan_pipelines(design(a)),id)$x[,p$role=="qc"],
                                      r$fits[[id]]$x[,p$role=="qc"]))
tmp <- tempfile(); export_pipeline(r,tmp)
stopifnot(identical(readRDS(file.path(tmp,"corrected.rds")),r$fits[[r$selected]]$x),
          fails(export_pipeline(r,tmp)),fails(export_pipeline(ru,tempfile())))
source(file.path(tmp,"replay.R"),local=new.env(),chdir=TRUE)
unlink(tmp,recursive=TRUE)
