options(stringsAsFactors=FALSE)
RNGkind("Mersenne-Twister","Inversion","Rejection")
csv <- function(n) read.csv(file.path(orig,paste0(n,".csv")))
dataR <- function(n) readRDS(file.path(orig,paste0(n,".rds")))
eq <- function(x,y,eps=1e-9) {
  if(length(x)!=length(y)||!identical(is.na(x),is.na(y))||
     any(abs(x-y)>eps*pmax(1,abs(y)),na.rm=TRUE)) stop("Mismatch in ",deparse(sys.call()))
}
se <- function(x) sd(x)/sqrt(length(x))
cp <- function(x,n,alternative="two.sided") as.numeric(binom.test(x,n,alternative=alternative)$conf.int)
set.seed(26090920)
dd <- csv("drift_comparisons")
B <- 5000L
stopifnot(nrow(dd)==63L)
for (r in c(0,.5,.8,.9,.95,.99,1)) {
  t <- array(NA_integer_,dim=c(B,3,3))
  aa <- bb <- un <- numeric(B)
  for (k in 1:20) {
    g <- (-1)^(k+1)*r
    zz <- rnorm(B); yy <- rnorm(B)
    aa <- aa+sqrt(300)*zz
    bb <- bb+sqrt(300)*(g*zz+sqrt(1-g^2)*yy)
    un <- un+sqrt(300)*((1-r^2)*zz-g*sqrt(1-r^2)*yy)
    n <- k*300; h <- n*(1-r^2)
    off <- (k%%2)*300*r
    v <- c(n+off,n-off)
    localR <- if(h>0) sqrt((h+100)*log(400*(1+h/100)))/h else Inf
    fullR <- if(min(v)>0) sqrt(mean((v+100)/v^2)*log(400*prod(1+v/100))) else Inf
    for (s in 1:3) {
      beta <- c(.05,.05,.12)[s]
      if (h>0) {
        hit <- abs(beta+un/h)>.05+localR
        t[hit & is.na(t[,s,1]),s,1] <- n
      }
      if (is.finite(fullR)) {
        sa <- aa+n*(beta+if(s==2) r^2*.07 else 0)
        sb <- bb+off*(if(s==2) .12 else beta)
        m <- .5*((sa+sb)/v[1]+(sa-sb)/v[2])
        hit <- abs(m)>.05+fullR
        t[hit & is.na(t[,s,2]),s,2] <- n
      }
    }
  }
  random <- runif(B)<.05
  for(s in 1:3) {
    flag <- if(h>0) un+(s==3)*.07*h > sqrt(h)*qnorm(.95) else random
    t[flag,s,3] <- 6000
  }
  for(s in 1:3) for(j in 1:3) {
    row <- dd[dd$rho==r & dd$scenario==unique(dd$scenario)[s] & dd$method==unique(dd$method)[j],]
    stopifnot(nrow(row)==1)
    x <- t[,s,j]; nHit <- sum(!is.na(x)); p <- nHit/B
    eq(row$crossing_rate,p); eq(row$mean_truncated_n,mean(replace(x,is.na(x),6000)))
    eq(row$crossing_upper95,cp(nHit,B,"less")[2])
    eq(row$crossing_mcse,sqrt(p*(1-p)/B));eq(row$censored_fraction,1-p)
    eq(row$drift_KL,.07^2*h/2);eq(row$common_KL,14.7)
    eq(row$local_information,h);eq(row$robust_power_envelope,1-pnorm(qnorm(.95)-.07*sqrt(h)))
  }
  stopifnot(identical(t[,1,1],t[,2,1]))
  if(r==1) stopifnot(identical(t[,2,2],t[,3,2]),all(is.na(t[,,1])))
}
cat("Figure 2. Independent reduced scores and pooled eigenvalue intervals reproduced all 63 rows.\n")
set.seed(250919)
W <- matrix(rnorm(5000L*500L),5000L)
for(j in 2:500) W[,j] <- W[,j-1]+W[,j]
pa <- csv("paired_decisions_summary")
stopifnot(nrow(pa)==12L)
firstIndex <- function(mat) {
  z <- max.col(mat,ties.method="first")
  z[rowSums(mat)==0] <- 501L
  z
}
for(i in 1:12) {
  row <- pa[i,]; ratio <- row$ratio
  dh <- 40*(1-row$rho^2); H <- dh*(1:500)
  center <- abs(sweep(W*sqrt(dh),2,H,"/")+.05*ratio)
  radius <- sqrt((H+100)*log(400*(1+H/100)))/H
  o <- firstIndex(sweep(center,2,radius,"-")>.05)
  u <- firstIndex(sweep(center,2,radius,"+")<.05)
  stopifnot(all(o!=u | o==501))
  for(key in c("meaningful","negligible","unresolved")) {
    hits <- sum(switch(key,meaningful=o<u,negligible=u<o,unresolved=o==u))
    eq(row[[key]],hits/B)
    eq(unlist(row[paste0(key,c("_lower","_upper"))],use.names=FALSE),cp(hits,B))
  }
  time <- 40*pmin(500,o,u)
  eq(row$mean_truncated_n,mean(time));eq(row$mcse_n,se(time))
  eq(row$false_first,mean((ratio<=1 & o<u)|(ratio>=1 & u<o)))
  eq(row$false_ever,mean((ratio<=1 & o<=500)|(ratio>=1 & u<=500)))
}
rm(W,center)
cat("Figure 3. Reconstructed every row, exact binomial limits, times and full-path errors.\n")

set.seed(26090820)
B <- 3000L
X <- matrix(rnorm(640*8),640,8)
x <- .8*X[,1]+.6*rnorm(640)
Y <- sweep(matrix(rnorm(B*640),B),2,.35*x,"+")
bt <- dataR("batching_replicates"); cross <- csv("batching_comparisons")
for(sz in as.integer(names(bt))) {
  a <- bt[[as.character(sz)]]
  loc <- sch <- rep(NA_integer_,B); H <- 0; U <- numeric(B)
  if(sz>8) for(last in seq(sz,640,sz)) {
    ix <- (last-sz+1):last
    Z <- X[ix,]
    res <- x[ix]-Z%*%solve(crossprod(Z),crossprod(Z,x[ix]))
    H <- H+drop(crossprod(res))
    U <- U+drop(Y[,ix]%*%res)
    excess <- abs(U)-H*.05
    loc[is.na(loc)&excess>sqrt((H+100)*log(400*(1+H/100)))] <- last
    sch[is.na(sch)&excess>sqrt(H)*qnorm(1-.025*sz/640)] <- last
    if(sz==640)stopifnot(all(a$pooled_final==(excess>sqrt(H)*qnorm(.975))))
  }
  eq(H,cross$information[match(sz,cross$batch_size)])
  eq(loc,a$local);eq(sch,a$scheduled)
}
cat("Figure S1. Direct regressions confirmed all path decisions and all retained information values.\n")
ng <- dataR("near_margin_replicates")
B <- 5000
set.seed(26090981)
f <- array(NA_real_,dim(ng$first))
W <- numeric(B); prev <- 0
for(n in ng$times) {
  W <- W+sqrt(n-prev)*rnorm(B);prev <- n
  tau <- 2^(-6:3)/10
  bounds <- function(z) mean(exp(z^2/(2*(n+tau^(-2))))/sqrt(1+n*tau^2))-20
  fixed <- sqrt((n+100)*log(400*(1+n/100)))
  mix <- uniroot(bounds,c(0,1.6*fixed),tol=1e-8)$root
  j <- floor(log2(n)); u <- log(pi^2*(1+j)^2/(.05*3))
  stitch <- sqrt(u)*(2^(j/2)+n/2^(j/2+1))
  gap <- abs(outer(W,n*ng$effects,"+"))-.05*n
  for(k in 1:3) {
    hits <- gap>c(fixed,mix,stitch)[k] & is.na(f[,,k])
    f[,,k][hits] <- n
  }
}
eq(f,ng$first)
cat("Figure S3. Boundary inversion confirmed 165,000 crossing times including noncrossings.\n")

set.seed(26090951)
B <- 200000L; x <- y <- numeric(B)
maxima <- matrix(0,B,3)
for(j in 1:200) {
  x <- x+rnorm(B); y <- y+rnorm(B)
  val <- (x*x+y*y)/j
  for(k in which(j%%c(40,10,1)==0)) maxima[,k] <- pmax(maxima[,k],val)
}
crit <- apply(maxima,2,function(v) sort(v)[190498])
eq(crit,csv("sequential_calibration")$critical)
qbox <- function(x,y,ev) {
  a <- mean(ev); b <- diff(rev(ev))/2
  clamp <- function(v) pmax(-.05,pmin(.05,v))
  edge <- function(d,v) {
    u <- v-clamp(v+d*b/a)
    a*(u*u+d*d)+2*b*d*u
  }
  z <- pmin(edge(x-.05,y),edge(x+.05,y),edge(y-.05,x),edge(y+.05,x))
  z[abs(x)<=.05 & abs(y)<=.05] <- 0
  z
}
set.seed(26090819)
B <- 3000L
seqs <- dataR("sequential_replicates")
for(rho in c(0,.9)) {
  allZ <- matrix(0,B,20); sumsq <- numeric(B)
  first <- array(NA_real_,c(B,5,3,5))
  for(j in 1:200) {
    n <- 40*j
    z <- matrix(rnorm(B*20),B)
    sumsq <- sumsq+rowSums(z*z)+rchisq(B,20)
    allZ <- allZ+z
    rss <- sumsq-rowSums(allZ*allZ)/j
    y <- allZ[,2]*sqrt(40)/(n*sqrt(1-rho^2))
    x <- allZ[,1]*sqrt(40)/n-rho*y
    mu <- n*c(1+rho,1-rho)
    local <- mu^2/(mu+100)
    threshold <- log(400*prod(1+mu/100))
    c0 <- exp(-threshold/(n-18))
    inv <- (c0-1)*mu+local
    for(e in 1:5) {
      X <- x+seqs$effects[e,1];Y <- y+seqs$effects[e,2]
      q <- qbox(X,Y,mu)
      yes <- qbox(X,Y,local)>threshold
      invyes <- if(min(inv)>0) qbox(X,Y,inv)>rss*(1-c0) else rep(FALSE,B)
      for(k in which(j%%c(40,10,1)==0)) {
        K <- seqs$schedules[k]
        m <- j*K/200
        tests <- cbind(yes,q>2*log(20*K),invyes,q>2*log(20*m*(m+1)),q>crit[k])
        prior <- first[,e,k,]
        prior[tests & is.na(prior)] <- n
        first[,e,k,] <- prior
      }
    }
  }
  eq(first,seqs$first[[as.character(rho)]])
}
cat("Figure 1. Recomputed all three critical values and 450,000 path outcomes using primal box distances.\n")

ellipseDistance <- function(U,k) {
  x <- (U[,1]+U[,2])/(k*sqrt(2))
  y <- (U[,2]-U[,1])/(k*sqrt(2))
  b <- .06^2; d <- .03^2
  f <- x*x/b+y*y/d>1
  xx <- x[f]^2; yy <- y[f]^2
  h <- rep(0,length(xx))
  if(!length(h)) return(numeric(nrow(U)))
  for(iter in 1:50) {
    X <- b*xx/(b+h)^2; Y <- d*yy/(d+h)^2
    residual <- X+Y-1
    if(max(abs(residual))<1e-12) break
    h <- h+residual/(2*(X/(b+h)+Y/(d+h)))
  }
  stopifnot(max(abs(residual))<1e-12)
  ans <- numeric(nrow(U));ans[f] <- h^2*(xx/(b+h)^2+yy/(d+h)^2)
  ans
}
st <- dataR("stopping_efficiency_paths")
B <- 3000L
for(g in 1:3) {
  obj <- st$records[[g]]
  spec <- obj$spec
  set.seed(26091129+g)
  eig <- eigen(spec$H,symmetric=TRUE)
  A <- diag(sqrt(pmax(0,eig$values)))%*%t(eig$vectors)
  U <- matrix(0,B,2)
  hits <- array(NA_real_,c(B,6,2))
  dr <- spec$a-obj$null_projection
  off <- drop(crossprod(spec$H%*%(spec$a+obj$null_projection),dr))/2
  for(k in 1:obj$last_cohort) {
    U <- U+matrix(rnorm(B*2),B)%*%A
    U <- sweep(U,2,drop(spec$H%*%spec$a),"+")
    invisible(rnorm(B))
    penalty <- sum(log(1+eig$values*k/100))
    gap <- switch(g,
      pmax(0,abs(U[,1])-.05*k)^2/(100+k)+pmax(0,abs(U[,2])-.05*k/4)^2/(100+k/4),
      pmax(0,abs(U[,1]-U[,2])-.1*k)^2/(2*(100+k)),
      ellipseDistance(U,k)*k^2/(k+100))
    statistics <- list(.5*(gap-penalty), drop(U%*%dr)-k*off)
    for(j in 1:2) {
      xx <- hits[,,j]
      xx[is.na(xx) & outer(statistics[[j]],-log(st$levels),">=")] <- k
      hits[,,j] <- xx
    }
  }
  eq(as.numeric(hits),as.numeric(obj$times))
}
cat("Figure S2. Recovered all 108,000 times in the reduced experiment including the primal ellipse check.\n")

set.seed(26090921)
B <- 30000
V <- U <- H <- numeric(B); alive <- seq_len(B); T <- rep(30,B)
for(k in 1:30) {
  r <- ifelse(V[alive]>=0,.85,-.2)
  zz <- rnorm(length(r)); yy <- rnorm(length(r))
  q <- sqrt(1-r*r)
  U[alive] <- U[alive]+4.8*q^2+sqrt(40)*q*(q*zz-r*yy)
  H[alive] <- H[alive]+40*q^2
  V[alive] <- V[alive]+40*(.12*r+.25*tanh(V[alive]/40))+sqrt(40)*(r*zz+q*yy)
  keep <- abs(V[alive])<=100 & abs(U[alive]-.05*H[alive])<=2.5*sqrt(1+H[alive])
  T[alive[!keep]] <- k
  alive <- alive[keep]
}
ad <- csv("adaptive_drift_kl")
m <- .07*(U-.12*H); KL <- .07^2*H/2
eq(c(mean(T),mean(m+KL),mean(KL),mean(m),se(m)),unname(unlist(ad[3:7])))
cat("Adaptive diagnostic. Reduced innovations confirmed the 30,000-path stopped averages and error.\n")
