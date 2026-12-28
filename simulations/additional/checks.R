options(digits=14)
RNGkind("Mersenne-Twister","Inversion","Rejection")
d <- read.csv("results/schedule.csv")
K <- 10; paths <- 20000
set.seed(398102)
M <- matrix(rnorm(K*paths),paths,K)
means <- t(apply(M,1,cumsum))/rep((1:K)*sqrt(2000),each=paths)
cal <- read.csv("results/calibration.csv")
n <- 2000*(1:K)
local <- sqrt((n+100)*(2*log(20)+log1p(n/100)))/n
probs <- function(b,outer,w,lag){
  dec <- integer(paths); time <- rep(max(n),paths)
  ever <- rep(FALSE,paths)
  lastout <- lastin <- matrix(FALSE,paths,K)
  for(i in 1:K) {
    lo <- b+means[,i]-w[i]
    hi <- b+means[,i]+w[i]
    lastout[,i] <- lo>.05 | hi< -.05
    lastin[,i] <- lo> -outer & hi<outer
    if(i<=lag) next
    o <- lastout[,i]&lastout[,i-lag]
    u <- lastin[,i]&lastin[,i-lag]
    ever <- ever | (abs(b)<=.05 & o) | (abs(b)>=outer & u)
    h <- (o | u) & dec==0
    dec[h] <- ifelse(o[h],1,-1)
    time[h] <- n[i]
  }
  c(mean(dec==1),mean(dec== -1),mean(ever),mean(time))
}
for(j in 1:nrow(d)) {
  w <- switch(d$method[j],local=local,localAff=local,Seq95=qnorm(.975)/sqrt(n),
              SeqAdjusted=cal$affirmed/sqrt(n),finite=cal$unconfirmed/sqrt(n),
              mix=sqrt((n+100)*pmax(0,cal$mix0+log1p(n/100)))/n,
              mixAff=sqrt((n+100)*pmax(0,cal$mix2+log1p(n/100)))/n)
  if(d$method[j] %in% c("SeqAdjusted","finite","mixAff","mix"))
    w <- pmax(w,(d$outer.margin[j]-.05)/2)
  direct <- probs(d$beta[j],d$outer.margin[j],w,d$lag.obs[j]/2000)
  stopifnot(max(abs(direct-unlist(d[j,c("outward","inward","false.ever","mean.n")])))<1e-8)
}
cat("First decisions and path errors reproduced for all",nrow(d),"schedule rows.\n")
set.seed(398103)
E <- matrix(rnorm(500*paths),paths,500)
V <- matrix(rchisq(500*paths,38),paths,500)
invisible(rchisq(paths,30))
U <- rchisq(paths,120)/qchisq(.01,120)
B <- read.csv("results/variance_scale.csv")
T <- read.csv("results/variation.csv")
methods <- c("known","pilot120","uiScore","uiRSS","scale025","grid")
hit <- matrix(0L,paths,length(methods))
t <- matrix(20000,paths,length(methods))
err <- matrix(FALSE,paths,3L)
s <- q <- rss <- w <- numeric(paths)
for (k in 1:500) {
  H <- 40*k
  w <- w+sqrt(40)*E[,k]
  s <- w+.075*H
  q <- q+(E[,k]+sqrt(40)*.075)^2
  rss <- rss+V[,k]
  mn <- s/H
  z <- pmin(.05,pmax(-.05,mn))
  y <- ifelse(mn<0,-.05,.05)
  evalue <- function(a,v=1,tau=.1,S=s) {
    lam <- v/tau^2
    exp(-.5*log(1+H/lam)+(S-H*a)^2/(2*v*(H+lam)))
  }
  universal <- function(a,D,Q){
    num <- -.5*log1p(H/100)+lgamma(2+D/2)-
      (2+D/2)*log(1+.5*(Q-s^2/(H+100)))
    loss <- Q-2*s*a+H*a^2
    num+D/2*(1+log(pmax(0,loss)/D))>log(20)
  }
  flags <- function(a) cbind(evalue(a)>20,evalue(a,U)>25,
      universal(a,k,q),universal(a,39*k,q+rss),evalue(a,tau=.025)>20,
      (evalue(a,tau=.0125)+evalue(a,tau=.025)+evalue(a,tau=.05)+evalue(a))>80)
  out <- flags(z)
  inside <- flags(y)&(abs(mn)<.05)
  now <- hit==0 & (out|inside)
  hit[now] <- ifelse(out[now],1L,-1L)
  t[now] <- H
  st <- w+.065*H
  for (j in 1:3) {
    add <- .015*(j-1)
    outer <- .05+add; inner <- .05-add
    err[,j] <- err[,j] | (evalue(pmin(outer,pmax(-outer,st/H)),S=st)>20) |
      ((abs(st/H)<inner)&evalue(ifelse(st<0,-inner,inner),S=st)>20)
  }
}
for(j in seq_along(methods)){
  b <- subset(B,method==methods[j] & rho==0 & beta==.075)
  stopifnot(nrow(b)==1,abs(mean(t[,j])-b$mean.n)<1e-8,abs(mean(hit[,j]==1)-b$outward)<1e-12)
}
stopifnot(max(abs(colMeans(err)-subset(T,drift=="plus" & r==.015 & beta==.05)$false.ever))<1e-12)
cat("Direct profiles reproduced selected variance, scale and target-drift results.\n")
plug <- integrate(function(s) 4*dnorm(s)*pnorm(-sqrt(
  (2+100*s^2)*s^2/2*(2*log(20)+log1p(2/(100*s^2))))),0,Inf,
  rel.tol=1e-10)$value
stopifnot(abs(plug-read.csv("results/plugin.csv")$point.false[1])<1e-8)
for (p in c(1,2,39)) for (x in c(0,.05,1,10)) {
  f <- function(v) .5*(x/v+p*(1/v-1+log(v)))
  minimum <- optimize(f,c(.2,20),tol=1e-10)
  stopifnot(abs(minimum$minimum-1-x/p)<1e-5,
            abs(minimum$objective-p/2*log1p(x/p))<1e-10)
}
cat("Plug-in tail integration and Gaussian variance minimization checked.\n")
