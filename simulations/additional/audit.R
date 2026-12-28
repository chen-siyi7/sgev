options(stringsAsFactors=FALSE, digits=15)
RNGkind("Mersenne-Twister","Inversion","Rejection")
read <- function(key) read.csv(file.path("results",paste0(key,".csv")))
B <- 20000L
N <- 20000L
same <- function(x,y,tol=2e-9) {
  if(length(x)!=length(y)||!all(is.finite(x))||!all(is.finite(y))||
     max(abs(x-y))>tol) {
    print(list(reconstructed=x,reported=y))
    stop("Mismatch in reconstructed simulation")
  }
}
verify <- function(tab,first,time,ever,b,outer=.05,extra=0,base=1L) {
  err1 <- (abs(b)<=.05 & first==1) | (abs(b)>=outer & first== -1)
  stopifnot(nrow(tab)==1L,tab$reps==B,all(!err1|ever))
  ci <- binom.test(sum(ever),B)$conf.int
  value <- c(outward=mean(first==1),inward=mean(first== -1),
    unresolved=mean(!first),false.first=mean(err1),false.ever=mean(ever),
    false.lower=ci[1],false.upper=ci[2],mean.n=mean(time),
    mcse.n=sd(time)/sqrt(B),mean.n.with.pilot=mean(time)+extra)
  same(value,as.numeric(tab[1,names(value)]))
  if(!is.null(base)&&length(base)>1) {
    u <- (first==1)-(base$first==1)
    v <- (first== -1)-(base$first== -1)
    w <- time-base$time
    pair <- c(diff.out=mean(u),se.out=sd(u)/sqrt(B),
      diff.in=mean(v),se.in=sd(v)/sqrt(B),diff.n=mean(w),se.n=sd(w)/sqrt(B))
    same(pair,as.numeric(tab[1,names(pair)]))
  }
}
brownian <- function(n) t(apply(matrix(rnorm(10*n),n),1,cumsum))
set.seed(398101)
z <- abs(sweep(brownian(100000),2,sqrt(1:10),"/"))
a <- read("calibration")
stopifnot(a$M==100000,a$idx==95311,
          pbinom(a$idx-1,a$M,.951,lower.tail=FALSE)<.001,
          pbinom(a$idx-2,a$M,.951,lower.tail=FALSE)>.001)
c0 <- sort(apply(z,1,max))[95311]
c2 <- sort(apply(pmin(z[,1:8],z[,3:10]),1,max))[95311]
same(c(c0,c2,qnorm(.975)),as.numeric(a[1,3:5]))
set.seed(398102)
n <- 2000*(1:10)
err <- sweep(brownian(B),2,sqrt(2000)/n,"*")
loc <- sqrt((n+100)*(log(400)+log(1+n/100)))/n
d <- read("schedule")
stopifnot(nrow(d)==140)
logStat <- sweep(z^2,2,n/(n+100),"*")-matrix(log(1+n/100),100000,10,byrow=TRUE)
m0 <- sort(apply(logStat,1,max))[95311]
m2 <- sort(apply(pmin(logStat[,1:8],logStat[,3:10]),1,max))[95311]
same(c(m0,m2),c(a$mix0,a$mix2))
pairs <- read("shape_pairs")
stopifnot(nrow(pairs)==40)
for(outer in c(.05,.07)) for(b in unique(d$beta)) {
 for(id in c("local","localAff","Seq95","SeqAdjusted","finite","mixAff","mix")){
  tab <- d[d$beta==b & d$outer.margin==outer & d$method==id,]
  half <- switch(id,local=loc,localAff=loc,Seq95=qnorm(.975)/sqrt(n),
                 SeqAdjusted=c2/sqrt(n),finite=c0/sqrt(n),
                 mixAff=sqrt((n+100)*pmax(0,m2+log(1+n/100)))/n,
                 mix=sqrt((n+100)*pmax(0,m0+log(1+n/100)))/n)
  if(id %in% c("SeqAdjusted","finite","mixAff","mix")) {
    stopifnot(all(half>(outer-.05)/2))
    half <- pmax(half,(outer-.05)/2)
  }
  lag <- if(id%in%c("local","finite","mix")) 0L else 2L
  stopifnot(tab$lag.obs==lag*2000)
  lo <- sweep(b+err,2,half,"-")
  hi <- sweep(b+err,2,half,"+")
  excl <- lo>.05 | hi< -.05
  incl <- lo> -outer & hi<outer
  f <- integer(B); t <- rep(N,B); bad <- rep(FALSE,B)
  for(k in 10:(1+lag)){
   o <- excl[,k]&excl[,k-lag]; i <- incl[,k]&incl[,k-lag]
   stopifnot(!any(i&o))
   f[o] <- 1; f[i] <- -1; t[o|i] <- n[k]
   bad <- bad | (o & abs(b)<=.05) | (i & abs(b)>=outer)
  }
  if(id=="local") ref <- list(first=f,time=t)
  pos <- cbind(seq_len(B),t/2000)
  same(tab$terminal.miss,mean(lo[pos]>b|hi[pos]<b))
  verify(tab,f,t,bad,b,outer,base=ref)
  if(id=="SeqAdjusted") v2 <- cbind(f==1,f== -1,t,bad)
  if(id=="finite") v0 <- cbind(f==1,f== -1,t,bad)
  if(id %in% c("mixAff","mix")) {
    comp <- if(lag==2) v2 else v0
    y <- cbind(f==1,f== -1,t,bad)-comp
    p <- pairs[pairs$beta==b & pairs$lag.obs==2000*lag & pairs$outer.margin==outer,]
    stopifnot(nrow(p)==1L)
    same(colMeans(y),as.numeric(p[1,c(4,6,8,10)]))
    same(sqrt(colSums(sweep(y,2,colMeans(y),"-")^2)/(B*(B-1))),as.numeric(p[1,c(5,7,9,11)]))
    stat <- function(u) {
      tmp <- sweep(u,2,n/sqrt(n+100),"*")
      sweep(tmp^2,2,log1p(n/100),"-")
    }
    cut <- if(lag==2)m2 else m0
    stopifnot(all(excl==(stat(pmax(abs(err+b)-.05,0))>cut)),
              all(incl==(stat(pmax(-abs(err+b)+outer,0))>cut)))
  }
 }
}
tost <- read("inward")
stopifnot(nrow(tost)==14)
for(b in unique(tost$beta)) {
 pos <- neg <- b+err
 for(j in 1:10) {
  k <- n[j]
  side <- function(y) {
   x <- k*(.05-y)/sqrt(k+100)
   log(2)+pnorm(x,log.p=TRUE)+x*x/2-.5*log1p(k/100)
  }
  pos[,j] <- side(b+err[,j])
  neg[,j] <- side(-b-err[,j])
 }
 events <- list(profile=sweep(abs(err+b),2,.05-loc,"<"),TOSTE=pmin(pos,neg)>log(20))
 stopifnot(all(!events$profile | events$TOSTE))
 for(id in names(events)){
  mat <- events[[id]]
  f <- rowSums(mat)>0
  t <- rep(N,B)
  for(k in 10:1) t[mat[,k]] <- n[k]
  if(id=="profile"){t0<-t; f0<-f}
  tab <- tost[tost$beta==b & tost$method==id,]
  same(c(mean(f),mean(t),sd(t)/sqrt(B),mean(f-f0),sd(f-f0)/sqrt(B),
         mean(t-t0),sd(t-t0)/sqrt(B)),as.numeric(tab[1,3:9]))
 }
}
cat("Calibration constants, all 140 schedule rows, 40 paired contrasts and 14 inward rows agree.\n")
pp <- read("plugin")
for(k in pp$n) {
 density <- function(s) {
   lo <- sqrt((k+100*s^2)*s^2/k*(log(400)+log1p(k/(100*s^2))))
   4*(k-1)*s*dchisq((k-1)*s*s,k-1)*pnorm(-lo)
 }
 same(integrate(density,0,Inf,rel.tol=1e-10,abs.tol=1e-13)$value,
      pp$point.false[pp$n==k],2e-10)
}
set.seed(398103)
E <- matrix(rnorm(B*500),B)
V <- matrix(rchisq(B*500,38),B)
pil <- read("pilot")
inn <- read("internal")
us <- list()
for(q in c(30,120,480)) {
  u <- rchisq(B,q)/qchisq(.01,q)
  us[[paste0("pilot",q)]] <- u
  same(c(mean(u),mean(u<1),median(u)),as.numeric(pil[pil$df==q,2:4]))
}
for(J in c(3,12)){
  u <- Reduce("+",lapply(1:J,function(i) V[,i]))/qchisq(.01,38*J)
  us[[paste0("internal",J)]] <- u
  same(c(mean(u),mean(u<1),median(u)),as.numeric(inn[inn$J==J,3:5]))
}
variance <- read("variance_scale")
stopifnot(nrow(variance)==210)
for (rho in c(0,.8)) for(b in c(-.05,0,.025,.05,.075,.10,.15)){
 h <- 40-40*rho^2
 tab <- variance[variance$rho==rho & variance$beta==b,]
 ids <- tab$method
 stopifnot(length(unique(ids))==15,ids[1]=="known")
 f <- matrix(0L,B,15); t <- matrix(N,B,15); bad <- matrix(FALSE,B,15)
 z <- zz <- rss <- numeric(B)
 for (k in 1:500){
  z <- z+E[,k]; zz <- zz+E[,k]^2; rss <- rss+V[,k]
  H <- k*h
  m <- b+z/(k*sqrt(h))
  gap <- abs(m)-.05
  loss <- H*gap^2
  evidence <- function(v=1,s=.1) {
    x <- H*s*s/v
    (loss/v*(x/(1+x))-log1p(x))/2
  }
  universal <- function(resid,dim,s=1) {
    precision <- 100*s*s
    scale <- s^2+(resid+H*precision*m^2/(H+precision))/2
    logm <- .5*log(precision/(H+precision))+4*log(s)+lgamma(dim/2+2)-(dim/2+2)*log(scale)
    logm+dim/2*(1+log((resid+loss)/dim))>log(20)
  }
  r <- zz-z*z/k
  g1 <- evidence(s=.0125); g2 <- evidence(s=.025)
  g3 <- evidence(s=.05); g4 <- evidence()
  mix <- exp(pmin(g1,log(100)))+exp(pmin(g2,log(100)))+
         exp(pmin(g3,log(100)))+exp(pmin(g4,log(100)))
  cond <- list(known=g4>log(20),known04=g4>log(25),grid=mix>80,
      scale0125=g1>log(20),scale025=g2>log(20),scale05=g3>log(20),
      uiScore=universal(r,k),uiRSS=universal(r+rss,39*k),
      uiRSSlo=universal(r+rss,39*k,.5),uiRSShi=universal(r+rss,39*k,2))
  for(nm in names(us)) cond[[nm]] <- evidence(us[[nm]])>log(25)
  if(k<3) cond$internal3[] <- FALSE
  if(k<12) cond$internal12[] <- FALSE
  stopifnot(setequal(ids,names(cond)))
  active <- do.call(cbind,cond[ids])
  stopifnot(!any(active & gap==0))
  idx <- active & f==0L
  f[idx] <- (active*sign(gap))[idx]
  t[idx] <- k*40
  bad <- bad | (active & ((gap>0 & abs(b)<=.05)|(gap<0 & abs(b)>=.05)))
 }
 ref <- list(first=f[,1],time=t[,1])
 for(j in seq_along(ids)){
  extra <- switch(ids[j],pilot30=32,pilot120=122,pilot480=482,0)
  verify(tab[j,],f[,j],t[,j],bad[,j],b,extra=extra,base=ref)
 }
 message("Direct variance and scale check, rho = ",rho," and beta = ",b)
}
cat("All 210 variance and scale rows, six plug-in integrals and calibration summaries agree.\n")

dr <- read("variation")
stopifnot(nrow(dr)==72)
for (r in c(.005,.015)) for(stream in c("plus","minus","alternating","feedback")) {
  offset <- noise <- numeric(B)
  centers <- c(0,.05,.1)
  f <- array(0L,c(B,3,3)); t <- array(N,c(B,3,3)); bad <- f!=0
  for (k in 1:500){
    H <- 40*k
    eps <- switch(stream,plus=r,minus=-r,alternating=if(k%%2) r else -r,
                  feedback=if(k==1) r else r*sign(E[,k-1]))
    offset <- offset+40*eps
    noise <- noise+sqrt(40)*E[,k]
    for (j in 1:3){
      b <- centers[j]
      u <- H*b+noise+offset
      cutoff <- (H+100)*(log(400)+log1p(H/100))
      for (l in 1:3){
        o <- pmax(0,abs(u)-H*(.05+(l-1)*r))^2>cutoff
        i <- pmax(0,H*(.05-(l-1)*r)-abs(u))^2>cutoff
        fired <- f[,j,l]==0 & (o|i)
        f[fired,j,l] <- (o-i)[fired]
        t[fired,j,l] <- H
        bad[,j,l] <- bad[,j,l] | (o & b<=.05) | (i & b>=.05)
      }
    }
  }
  for(j in 1:3) for(l in 1:3){
    b <- centers[j]
    tab <- dr[dr$beta==b & dr$r==r & dr$drift==stream &
               dr$method==c("naive","center","all")[l],]
    verify(tab,f[,j,l],t[,j,l],bad[,j,l],b,base=list(first=f[,j,1],time=t[,j,1]))
  }
}
cat("All 72 varying-target rows agree, including previous-sign shifts.\n")
for (a in c(0,.045,.055,.08,.12)) for (r in c(0,.005,.015,.06)) {
  g <- abs(a-.05)
  best <- optimize(function(t) pmax(abs(t-.05)-r,0)^2,c(a-r-1e-10,a+r+1e-10),
                   tol=1e-11)
  stopifnot(abs(best$objective-pmax(g-2*r,0)^2)<1e-8)
}
for (H in c(40,80,20000)) for (delta in c(.01,.025,.1)) {
  f <- function(tau) {
   lambda <- 1/tau^2
   -.5*log1p(H/lambda)+.5*(H+H^2*delta^2)/(H+lambda)
  }
  same(optimize(f,c(.00001,.5),maximum=TRUE,tol=1e-10)$maximum,delta,1e-6)
}
cat("Scalar separation and expected log scale checks passed.\n")

for(n in c(50,1000,4000)) for(x in c(-.02,0,.01,.05)) {
 z <- n*x/sqrt(n+100)
 atom <- function(t) exp(n*(t*x-t^2/2))*dnorm(t,0,.1)
 half <- 2*integrate(atom,0,Inf,rel.tol=1e-10)$value
 both <- integrate(atom,-Inf,Inf,rel.tol=1e-10)$value
 eq <- exp(z^2/2)/sqrt(1+n/100)
 same(half,2*pnorm(z)*eq,1e-8)
 same(both,eq,1e-8)
}
for(d in c(1,3,39)) for(s0 in c(.5,1,2)) {
 H <- 40; S <- 4; Q <- S^2/H + d-1
 kap <- (s0/.1)^2; b0 <- s0^2
 R <- Q-S^2/(H+kap)
 f <- function(w) sqrt(kap/(H+kap))*exp((d/2)*log(w)-w*R/2)*dgamma(w,2,rate=b0)
 closed <- .5*log(kap/(H+kap))+2*log(b0)+lgamma(d/2+2)-(d/2+2)*log(b0+R/2)
 same(log(integrate(f,0,Inf,rel.tol=1e-10,abs.tol=1e-15)$value),closed,1e-8)
}
for (c1 in c(0,.8,1)) {
 X <- cbind(c(c1,sqrt(1-c1^2),0),c(1,0,0),c(2,0,0))
 G <- crossprod(X)
 ev <- eigen(G,symmetric=TRUE)
 keep <- ev$values>1e-10
 wt <- ev$vectors[,keep,drop=FALSE]
 rank <- sum(keep)
 a <- .12; b <- .05
 mu <- G%*%c(a,0,0)
 nu <- G%*%c(b,c1*(a-b),0)
 L <- sum(drop(crossprod(wt,mu-nu))^2/ev$values[keep])
 same(L,(a-b)^2*(1-c1^2))
 for(u in c(1,1.0001,1.1,3)){
    val <- function(v) .5*(L/v+rank*(1/v-1+log(v)))
    optimum <- optimize(val,c(.001,u),tol=1e-11)
    v <- min(u,1+L/rank)
    same(optimum$objective,val(v),1e-8)
    stopifnot(val(v)>=L/(2*u)-1e-12, val(v)<=L/2+1e-12)
 }
}
cat("Half-normal, Gaussian and normal-inverse-gamma quadrature and constrained KL checks passed.\n")

rd <- function(x) read.csv(file.path("results",paste0(x,".csv")))
eq <- function(a,b,eps=1e-10) {
 stopifnot(length(a)==length(b),all(is.finite(a)),all(is.finite(b)),max(abs(a-b))<eps)
}
set.seed(398103)
B <- 20000L;K <- 500L
F <- matrix(0L,B,2)
u <- numeric(B)
for(j in 1:K) {
 H <- j*40
 u <- u+sqrt(40)*rnorm(B)
 x <- cbind(u+H*.055,u+H*.05+40*.005*(j%/%2))
 gap <- abs(x)-H*.05
 hit <- (gap^2/(H+100)-log1p(H/100))>2*log(20)
 ix <- F==0 & hit
 F[ix] <- sign(gap[ix])
}
a <- rd("competing_decisions")
eq(colSums(F==-1L),a$inward.first)
eq(colSums(F==1L),a$outward.first)
eq(colSums(F==0L),a$none)
d <- subset(rd("variation"),r==.005 & drift=="plus" & beta==.05 & method=="naive")
eq(c(d$outward,d$inward,d$unresolved)*B,as.numeric(a[1,3:5]))
cat("Confirmed all first decisions for the two drift examples.\n")
integrand <- function(z,which) {
 m <- abs(.05+z/sqrt(2)); distance <- abs(m-.05)
 lo <- numeric(length(z)); hi <- pmax(1,distance)
 for(j in 1:60) {
  v <- (lo+hi)*.5
  e2 <- 4*distance^2/(v*(2+100*v))-log1p(2/(100*v))
  yes <- e2>2*log(20)
  lo[yes] <- v[yes];hi[!yes] <- v[!yes]
 }
 prob <- pchisq(lo,1)*dnorm(z)
 if(which=="out")prob*(m>.05) else prob*(m<.05)
}
f <- function(x,y,z)integrate(integrand,x,y,which=z,subdivisions=1000,abs.tol=1e-11,rel.tol=1e-10)$value
a <- -.1*sqrt(2)
out <- f(-Inf,a,"out")+f(0,Inf,"out")
inn <- f(a,a/2,"in")+f(a/2,0,"in")
eq(rd("plugin_boundary")$probability[2:4],c(out,inn,out+inn),1e-8)
cat("An integral over the sample mean confirms both boundary probabilities and their sum.\n")

G <- diag(1000,2)
s <- c(150,0)
fn <- function(theta) {
 v <- drop(s-G%*%theta)
 0.5*(sum(v*solve(G+100*diag(2),v))-as.numeric(determinant(diag(2)+G/100)$modulus))
}
opt <- optim(c(.04,.001),fn,method="L-BFGS-B",lower=c(-.05,-Inf),upper=c(.05,Inf))
eff <- optimize(function(m) .5*((s[1]-1000*m)^2/1100-log(11)),c(-.05,.05),tol=1e-12)
eq(exp(c(eff$objective,eff$objective,opt$value)),rd("pooled_example")$e,1e-5)
cat("The efficient and full-score profile example agrees with numerical minimization.\n")
