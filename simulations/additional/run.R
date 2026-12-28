options(stringsAsFactors = FALSE, digits = 15)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dir.create("results", showWarnings = FALSE)
B <- 20000L
K <- 500L
m <- 40L
N <- m*K
delta <- .05
alpha <- .05
eta <- .01
tau <- .10
truth <- c(-.05, 0, .025, .05, .075, .10, .15)
savecsv <- function(x, name) write.csv(x,paste0("results/",name,".csv"),row.names=FALSE)
rad <- function(H, v=1, a=alpha, scale=tau) {
  lambda <- v/scale^2
  sqrt(v*(H+lambda)*(2*log(1/a)+log1p(H/lambda)))/H
}
uiRadius <- function(H,S,Q,d,base=1) {
  b0 <- base^2; kappa <- (base/tau)^2
  rss <- pmax(0, Q-S^2/H)
  tail <- b0 + .5*(rss + (S/H)^2*H*kappa/(H+kappa))
  logM <- -.5*log1p(H/kappa) + 2*log(b0) - lgamma(2) +
    lgamma(d/2+2) - (d/2+2)*log(tail)
  crit <- d*exp(2*(log(1/alpha)-logM)/d-1)
  stopifnot(all(crit>=rss*(1-1e-9)))
  sqrt(pmax(0,crit-rss)/H)
}
grid <- c(.0125,.025,.05,.10)
mixrad <- function(H) {
  ll <- 1/grid^2
  gapfun <- function(r) mean(exp((H^2*r^2/(H+ll)-log1p(H/ll))/2))-1/alpha
  uniroot(gapfun, c(0,min(rad(H,scale=grid)) * 2),tol=1e-12)$root
}
bin <- function(x) {
  k <- sum(x); n <- length(x)
  c(rate=k/n, lower=if (k==0) 0 else qbeta(.025,k,n-k+1),
    upper=if (k==n) 1 else qbeta(.975,k+1,n-k))
}
summarize <- function(f,t,bad,beta,method,ref,lo=delta,hi=delta,extras=0) {
  stopifnot(all(f %in% -1:1),all(t<=N),all(t[f==0]==N))
  false1 <- (abs(beta)<=lo & f==1L) | (abs(beta)>=hi & f== -1L)
  stopifnot(all(!false1|bad))
  d1 <- (f==1L)-(ref$f==1L); d2 <- (f== -1L)-(ref$f== -1L); dt <- t-ref$t
  ci <- bin(bad)
  data.frame(beta, method, reps=length(t), outward=mean(f==1L), inward=mean(f== -1L),
     unresolved=mean(f==0L), false.first=mean(false1), false.ever=unname(ci[1]),
     false.lower=unname(ci[2]), false.upper=unname(ci[3]),
     mean.n=mean(t), mcse.n=sd(t)/sqrt(length(t)), mean.n.with.pilot=mean(t)+extras,
     diff.out=mean(d1), se.out=sd(d1)/sqrt(length(t)),
     diff.in=mean(d2), se.in=sd(d2)/sqrt(length(t)),
     diff.n=mean(dt),se.n=sd(dt)/sqrt(length(t)))
}
alerts <- function(est,width,lo,hi) {
  outside <- abs(est)-width>lo; inside <- abs(est)+width<hi
  stopifnot(!any(outside & inside))
  outside-inside
}
affirm <- function(raw,lag) {
  if (!lag) return(raw)
  k <- ncol(raw)
  prev <- cbind(matrix(0L,nrow(raw),lag),raw[,seq_len(k-lag),drop=FALSE])
  raw*(raw==prev)
}
stopifnot(identical(as.numeric(affirm(matrix(c(1,0,1,-1,1),1),2)),c(0,0,1,0,1)),
          all(affirm(matrix(c(1,0,-1),1),2)==0),
          all(alerts(c(.04,.06),.01,.05,.05)==0))
looks <- seq(2000,N,by=2000)
L <- length(looks)
brown <- function(n) {
  x <- matrix(rnorm(n*L),n,L)
  for(k in 2:L) x[,k] <- x[,k]+x[,k-1L]
  sweep(x,2,sqrt(1:L),"/")
}
set.seed(398101)
M <- 100000L
Zcal <- abs(brown(M))
idx <- 1L+qbinom(.999,M,1-.049)
stopifnot(idx<=M, pbinom(idx-1L,M,.951,lower.tail=FALSE)<=.001)
crit <- function(lag,stat=Zcal) {
  score <- rep(-Inf,M)
  for (k in (1+lag):L) score <- pmax(score,pmin(stat[,k],stat[,k-lag]))
  sort(score,partial=idx)[idx]
}
c0 <- crit(0); c2 <- crit(2)
Acal <- sweep(sweep(Zcal^2,2,looks/(looks+100),"*"),2,log1p(looks/100),"-")
m0 <- crit(0,Acal); m2 <- crit(2,Acal)
shape <- function(cut) {
  d <- pmax(0, cut+log1p(looks/100))
  sqrt((looks+100)*d)/looks
}
calibratedWidth <- function(w,hi) pmax(w,(hi-delta)/2)
zeroCut <- -log1p(looks[3]/100)
stopifnot(shape(zeroCut)[1]==0, all(is.finite(shape(zeroCut))),
          all(calibratedWidth(shape(zeroCut),.07)>=(.07-delta)/2),
          all(calibratedWidth(0,.07)==(.07-delta)/2))
savecsv(data.frame(M, idx, unconfirmed=c0, affirmed=c2, nominal=qnorm(.975),
                   mix0=m0, mix2=m2),
        "calibration")
set.seed(398102)
Z <- brown(B)
W <- sweep(Z,2,sqrt(looks),"/")
local.r <- rad(looks)
schedules <- list(local=local.r, localAff=local.r, Seq95=qnorm(.975)/sqrt(looks),
                  SeqAdjusted=c2/sqrt(looks), finite=c0/sqrt(looks),
                  mixAff=shape(m2),mix=shape(m0))
records <- shapePairs <- list()
for (hi in c(.05,.07)) for (beta in c(-.07,-.05,0,.025,.05,.06,.07,.075,.10,.15)) {
  x <- W+beta
  for (nm in names(schedules)) {
    w <- schedules[[nm]]
    if(nm %in% c("SeqAdjusted","finite","mixAff","mix"))
      w <- calibratedWidth(w,hi)
    widths <- matrix(w,B,L,byrow=TRUE)
    raw <- alerts(x,widths,delta,hi)
    lag <- if(nm %in% c("Seq95","SeqAdjusted","localAff","mixAff")) 2L else 0L
    final <- affirm(raw,lag)
    first <- max.col(1L*(final!=0),ties.method="first")
    first[rowSums(final!=0)==0] <- L
    pos <- cbind(seq_len(B),first)
    f <- final[pos]; t <- looks[first]
    bad <- rowSums((abs(beta)<=delta & final==1) | (abs(beta)>=hi & final== -1))>0
    if(nm=="local") ref <- list(f=f,t=t)
    if(nm=="SeqAdjusted") adj <- list(f=f,t=t,bad=bad)
    if(nm=="finite") plain <- list(f=f,t=t,bad=bad)
    if(nm %in% c("mixAff","mix")) {
      comp <- if(lag==2L) adj else plain
      do <- (f==1)-(comp$f==1)
      di <- (f== -1)-(comp$f== -1)
      dt <- t-comp$t
      de <- bad-comp$bad
      shapePairs[[length(shapePairs)+1L]] <- data.frame(outer.margin=hi,beta,lag.obs=2000*lag,
          diff.out=mean(do),se.out=sd(do)/sqrt(B),diff.in=mean(di),se.in=sd(di)/sqrt(B),
          diff.n=mean(dt),se.n=sd(dt)/sqrt(B),diff.error=mean(de),se.error=sd(de)/sqrt(B))
    }
    records[[length(records)+1L]] <- cbind(outer.margin=hi,lag.obs=2000*lag,
         terminal.miss=mean(abs(x[pos]-beta)>widths[pos]),
         summarize(f,t,bad,beta,nm,ref,delta,hi))
  }
}
savecsv(do.call(rbind,records),"schedule")
savecsv(do.call(rbind,shapePairs),"shape_pairs")
tost <- list()
for (beta in truth) {
  d <- delta-abs(W+beta)
  z <- sweep(d,2,looks/sqrt(looks+1/tau^2),"*")
  lr <- sweep(z^2/2,2,.5*log1p(looks*tau^2),"-")
  ev <- list(profile=sweep(d,2,local.r,">"),
    TOSTE=(z>0 & lr+log(2)+pnorm(z,log.p=TRUE)>log(1/alpha)))
  for (name in names(ev)) {
    mm <- ev[[name]]; hit <- rowSums(mm)>0
    t <- looks[max.col(1L*mm,ties.method="first")]; t[!hit] <- N
    if (name=="profile") { basehit <- hit; baset <- t }
    tost[[length(tost)+1L]] <- data.frame(beta,method=name,rate=mean(hit),
      mean.n=mean(t),se.n=sd(t)/sqrt(B),
      diff=mean(hit-basehit),se=sd(hit-basehit)/sqrt(B),
      diff.n=mean(t-baset),se.diff.n=sd(t-baset)/sqrt(B))
  }
}
savecsv(do.call(rbind,tost),"inward")
message("Finite schedules and inward comparisons complete.")

set.seed(398103)
E <- matrix(rnorm(B*K),B,K)
R <- matrix(rchisq(B*K,38),B,K)
pilot.df <- c(30L,120L,480L)
pilot <- sapply(pilot.df,function(q) rchisq(B,q)/qchisq(eta,q))
savecsv(data.frame(df=pilot.df, mean.U=colMeans(pilot),
             under=colMeans(pilot<1),median.U=apply(pilot,2,median)),"pilot")
plug <- do.call(rbind,lapply(c(2,3,5,10,20,40),function(n) {
  g <- function(p) {
    v <- qchisq(p,n-1L)/(n-1L)
    2*pnorm(-sqrt(n)*rad(n,v))
  }
  data.frame(n,point.false=integrate(g,0,1,abs.tol=1e-12,rel.tol=1e-11,subdivisions=400L)$value)
}))
savecsv(plug,"plugin")
start <- c(3L,12L)
frozen <- sapply(start, function(J) rowSums(R[,seq_len(J),drop=FALSE])/qchisq(eta,38*J))
savecsv(data.frame(J=start,df=38*start,mean.U=colMeans(frozen),
                   under=colMeans(frozen<1),median.U=apply(frozen,2,median)),"internal")

variance <- list()
for (rho in c(0,.8)) {
  h <- m*(1-rho^2)
  Hs <- h*seq_len(K)
  mix <- vapply(Hs,mixrad,numeric(1))
  for(beta in truth) {
    methods <- c("known","known04","pilot30","pilot120","pilot480","uiScore",
                 "uiRSS","uiRSSlo","uiRSShi","scale0125","scale025","scale05","grid","internal3","internal12")
    extras <- c(0,0,pilot.df+2,rep(0,10))
    F <- matrix(0L,B,length(methods)); Tm <- matrix(N,B,length(methods))
    Bad <- F==1L
    S <- Q <- V <- numeric(B)
    for(k in seq_len(K)) {
      H <- Hs[k]
      y <- sqrt(h)*beta+E[,k]
      S <- S+sqrt(h)*y; Q <- Q+y^2; V <- V+R[,k]
      r <- list(rad(H),rad(H,a=alpha-eta),
                rad(H,pilot[,1],alpha-eta),rad(H,pilot[,2],alpha-eta),
                rad(H,pilot[,3],alpha-eta),uiRadius(H,S,Q,k),
                uiRadius(H,S,Q+V,39*k),uiRadius(H,S,Q+V,39*k,.5),
                uiRadius(H,S,Q+V,39*k,2),
                rad(H,scale=grid[1]),rad(H,scale=grid[2]),rad(H,scale=grid[3]),mix[k],
                if(k<start[1]) Inf else rad(H,frozen[,1],alpha-eta),
                if(k<start[2]) Inf else rad(H,frozen[,2],alpha-eta))
      gap <- abs(S/H)-delta
      for(j in seq_along(r)) {
        o <- gap>r[[j]]; i <- gap< -r[[j]]
        if(abs(beta)<=delta) Bad[,j] <- Bad[,j]|o
        if(abs(beta)>=delta) Bad[,j] <- Bad[,j]|i
        hit <- (F[,j]==0L) & (o|i)
        if(any(hit)) {
          F[hit,j] <- 2L*o[hit]-1L
          Tm[hit,j] <- k*m
        }
      }
      if(k%%100L==0L) {
        D <- 39*k; RSS <- Q+V-S^2/H
        logNum <- -.5*log1p(H/100) + lgamma(2+D/2) -
          (2+D/2)*log1p(.5*(Q+V-S^2/(H+100)))
        logEv <- logNum + D/2*(1+log((RSS+H*gap^2)/D))
        stopifnot(all((abs(gap)>r[[7]])==(logEv>log(20))))
        point <- Reduce("+",lapply(grid,function(tau)
          exp((H^2*gap^2/(H+1/tau^2)-log1p(H*tau^2))/2)))/length(grid)
        stopifnot(all((abs(gap)>r[[13]])==(point>20)))
      }
    }
    ref <- list(f=F[,1],t=Tm[,1])
    for (j in seq_along(methods)) {
      variance[[length(variance)+1L]] <- cbind(rho=rho,
        summarize(F[,j],Tm[,j],Bad[,j],beta,methods[j],ref,extras=extras[j]))
    }
    message("Variance and scale: correlation ",rho,", beta ",beta)
  }
}
savecsv(do.call(rbind,variance),"variance_scale")
variation <- list()
h <- 40
for(r in c(.005,.015)) for (drift in c("plus","minus","alternating","feedback")) {
  noise <- shift <- numeric(B)
  betas <- c(0,.05,.10)
  padding <- c(0,r,2*r)
  F <- array(0L,c(B,3L,3L)); Tm <- array(N,dim(F)); Bad <- F==1L
  for(k in seq_len(K)) {
    H <- h*k
    e <- switch(drift,plus=1,minus=-1,alternating=(-1)^(k-1),
                feedback=if(k==1L) 1 else sign(E[,k-1L]))
    shift <- shift+r*e
    noise <- noise+E[,k]
    base <- noise/sqrt(h)/k+shift/k
    for (b in 1:3) {
      beta <- betas[b]; gap <- abs(beta+base)-delta
      for(j in 1:3) {
        radius <- rad(H)+padding[j]
        o <- gap>radius; i <- gap< -radius
        if(beta<=delta) Bad[,b,j] <- Bad[,b,j]|o
        if(beta>=delta) Bad[,b,j] <- Bad[,b,j]|i
        hit <- (F[,b,j]==0L) & (o|i)
        if(any(hit)) {
          F[hit,b,j] <- 2L*o[hit]-1L
          Tm[hit,b,j] <- k*m
        }
      }
    }
  }
  for(b in 1:3) for(j in 1:3) {
    ref <- list(f=F[,b,1],t=Tm[,b,1])
    variation[[length(variation)+1L]] <- cbind(r=r,drift=drift,
      summarize(F[,b,j],Tm[,b,j],Bad[,b,j],betas[b],c("naive","center","all")[j],ref))
  }
}
savecsv(do.call(rbind,variation),"variation")
writeLines(capture.output(sessionInfo()),"results/session.txt")
