out <- commandArgs(trailingOnly=TRUE)
folder <- if(length(out)) out[1L] else "focus_results"
dir.create(folder,showWarnings=FALSE,recursive=TRUE)
options(digits=14)
RNGkind("Mersenne-Twister","Inversion","Rejection")
alpha <- .05
delta <- .05
tau <- .10
V <- function(H) (H+1/tau^2)/H^2
D <- function(H) log1p(H*tau^2)
radius <- function(H) sqrt(V(H)*(2*log(1/alpha)+D(H)))
set.seed(26090820)
W <- matrix(rnorm(640*8),640)
X <- .8*W[,1]+.6*rnorm(640)
one <- function(b) {
  parts <- split(seq_len(640),ceiling(seq_len(640)/b))
  h <- 0
  for(k in parts) {
    Z <- W[k,,drop=FALSE]
    if (b<=8L) {
      stopifnot(qr(t(Z))$rank==b)
    } else {
      zh <- qr.resid(qr(Z), X[k])
      h <- h+sum(zh^2)
    }
  }
  prob <- 0
  if(h>0) {
    edge <- delta+radius(h)
    prob <- pnorm(edge,.35,sd=1/sqrt(h),lower.tail=FALSE)+pnorm(-edge,.35,sd=1/sqrt(h))
    ref <- pchisq(h*edge^2,df=1,ncp=h*.35^2,lower.tail=FALSE)
    stopifnot(abs(ref-prob)<1e-9)
  }
  data.frame(cohort=b,H=h,fixed_n640=prob)
}
x <- do.call(rbind,lapply(c(4,8,16,32,64,128,640),one))
stopifnot(all(round(x$fixed_n640[3:6],4)==c(.3741,.7788,.8634,.8955)))
write.csv(x,file.path(folder,'grouping_fixed_end.csv'),row.names=FALSE)
print(x)
set.seed(670399)
B <- 40000L
A <- c(.025,.075)
r <- c(.020,.025,.030,.040,.050)
pars <- expand.grid(a=A,r=r)
mu <- with(pars, a+sign(delta-a)*r)
firstsign <- matrix(0L,B,length(mu))
everwrong <- firstsign>0
xnoise <- numeric(B)
for(k in 1:500) {
  xnoise <- xnoise+rnorm(B,0,sqrt(40))
  H <- k*40
  half <- radius(H)
  for(j in seq_along(mu)) {
    dist <- abs(mu[j]+xnoise/H)-delta
    outwards <- dist>half
    inwards <- dist< -half
    test <- dist^2/V(H)>2*log(20)+D(H)
    stopifnot(all(test==(outwards | inwards)))
    hits <- firstsign[,j]==0L & test
    firstsign[hits,j] <- 2L*outwards[hits]-1L
    everwrong[,j] <- everwrong[,j] | (if(pars$a[j]<delta) outwards else inwards)
  }
}
ans <- cbind(pars,truth=mu,firstWrong=colMeans(sweep(firstsign,2,sign(delta-pars$a),"*")>0),
             everWrong=colMeans(everwrong),undecided=colMeans(firstsign==0L))
ans$se <- sqrt(ans$everWrong*(1-ans$everWrong)/B)
stopifnot(all(round(ans$everWrong[c(3,5,7)]*B)==c(632L,1413L,8990L)))
write.csv(ans,file.path(folder,'reference_tolerance.csv'),row.names=FALSE)
print(ans)
cat("Counts for the three shifts reported in S5.8:",round(ans$everWrong[c(3,5,7)]*B),"of",B,"paths.\n")
