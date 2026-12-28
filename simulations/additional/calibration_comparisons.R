options(digits=9)
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(398103)
B <- 20000L
K <- 500L
Z <- matrix(rnorm(B*K),B)
Q <- matrix(rchisq(B*K,38),B)
P <- sapply(c(30,120,480),function(q)rchisq(B,q)/qchisq(.01,q))
U <- list(known=1, pilot480=P[,3],
          internal3=rowSums(Q[,1:3])/qchisq(.01,114),
          internal12=rowSums(Q[,1:12])/qchisq(.01,456),
          scale025=1, scale05=1, grid=1, pilot120=P[,2], scale0125=1)
start <- c(1,1,3,12,1,1,1,1,1)
extra <- c(0,482,0,0,0,0,0,122,0)
sizes <- c(.05,.04,.04,.04,.05,.05,.05,.04,.05)
scale <- c(.1,.1,.1,.1,.025,.05,.1,.1,.0125)
ref <- read.csv("results/variance_scale.csv")
for (rho in c(0,.8)) {
  h <- 40*(1-rho^2)
  time <- flag <- matrix(0,B,length(U),dimnames=list(NULL,names(U)))
  time[] <- 40*K
  w <- numeric(B)
  for (k in seq_len(K)) {
    w <- w+Z[,k]
    H <- h*k
    dist <- abs(.075+w/(k*sqrt(h)))-.05
    le <- function(v,s) .5*((H*dist)^2/(v*(H+v/s^2))-log1p(H*s^2/v))
    for (j in seq_along(U)) {
      if (k<start[j]) next
      if (names(U)[j]=="grid") {
        ev <- Reduce("+", lapply(c(.0125,.025,.05,.1), function(s) exp(le(1,s))))/4
        ok <- ev>1/sizes[j]
      } else ok <- le(U[[j]],scale[j])>log(1/sizes[j])
      who <- which(flag[,j]==0 & ok)
      flag[who,j] <- sign(dist[who])
      time[who,j] <- k*40
    }
  }
  total <- sweep(time,2,extra,"+")
  out <- 1*(flag==1)
  ans <- cbind(out=colMeans(out), inward=colMeans(flag== -1), monitor=colMeans(time), total=colMeans(total))
  {
    r <- ref[ref$rho==rho & ref$beta==.075,]
    r <- r[match(names(U),r$method),c("outward","inward","mean.n","mean.n.with.pilot")]
    stopifnot(max(abs(as.matrix(r)-ans))<1e-8)
  }
  if (rho==0) {
    id <- c("pilot120","pilot480","internal3","internal12")
    display <- cbind(monitoring=round(ans[id,"monitor"]),extra=extra[match(id,names(U))],
                     enrollment=round(ans[id,"total"]))
    stopifnot(all(display[,1]==c(16306,14880,16365,14933)),
              all(display[,2]==c(122,482,0,0)),
              all(display[,3]==c(16428,15362,16365,14933)))
    stopifnot(ans["pilot480","monitor"]<ans["internal12","monitor"],
              ans["pilot480","total"]>ans["internal12","total"],
              ans["pilot480","monitor"]<ans["internal3","monitor"],
              ans["pilot480","total"]<ans["internal3","total"])
    scales <- c("scale0125","scale025","scale05","known")
    stopifnot(scales[which.max(ans[scales,"out"])]=="scale025",
              scales[which.min(ans[scales,"monitor"])]=="scale05")
    cat("Enrollment comparison in Section S5.7\n"); print(display)
  }
  stopifnot(sign(ans["grid","out"]-ans["known","out"])==ifelse(rho==0,1,-1),
            sign(ans["grid","monitor"]-ans["known","monitor"])==ifelse(rho==0,-1,1))
  cat("rho =",rho,"\n")
  print(ans)
  print(do.call(rbind,lapply(list(c(2,3),c(2,4),c(7,1),c(5,6),c(8,1)),function(ix){
    ct <- function(X) X[,ix[1]]-X[,ix[2]]
    se <- function(x) sd(x)/sqrt(B)
    a <- ct(out); b <- ct(time); e <- ct(total)
    data.frame(first=names(U)[ix[1]],second=names(U)[ix[2]],out=mean(a),MCSE.out=se(a),
               monitoring=mean(b),MCSE.n=se(b),total=mean(e),MCSE.total=se(e))
  })),row.names=FALSE)
}
cat("All checks against the stored simulation results passed.\n")
