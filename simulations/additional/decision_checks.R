options(digits=10, stringsAsFactors=FALSE)
extra <- "results"
getextra <- function(name) read.csv(file.path(extra,paste0(name,".csv")))
eq <- function(u,v,tol=1e-9) {
  stopifnot(length(u)==length(v),all(is.finite(u)),all(is.finite(v)),max(abs(u-v))<tol)
}
delta <- .05
z1 <- c(-1,1,-1,1)/2
z2 <- c(-1,-1,1,1)/2
target <- c(z1,z1)
rho.values <- c(0,.3,.8,.99,1)
for (rho in rho.values) {
  b1 <- rho*z1+sqrt(1-rho^2)*z2
  b2 <- -rho*z1+sqrt(1-rho^2)*z2
  pooled <- matrix(c(b1,b2),ncol=1)
  separate <- cbind(c(b1,rep(0,4)),c(rep(0,4),b2))
  eq(sum(qr.resid(qr(pooled),target)^2),2)
  local.info <- sum(qr.resid(qr(separate),target)^2)
  eq(local.info,2*(1-rho^2))
  stopifnot((local.info<1e-12)==(rho==1))
}
cat("S1.1. The pooled design keeps information at all tested correlations. Local information vanishes only at perfect correlation.\n")

for (a in c(-.049,-.025,0,.025,.049)) for (h in c(.25,1,40)) for (v in c(.5,1,2)) {
  kl <- function(z) h*(a-z)^2/(2*v)
  left <- optimize(kl,c(-2,-delta),tol=1e-13)$objective
  right <- optimize(kl,c(delta,2),tol=1e-13)$objective
  eq(min(left,right),h*(delta-abs(a))^2/(2*v),1e-8)
}
cat("S4.9. With r = 0 the inward information agrees with minimization over the two sides of the null.\n")

corners <- as.matrix(expand.grid(rep(list(c(-delta,delta)),2)))
for (w in list(c(.5,.5),c(1,-1),c(-.3,2),c(1,0))) {
  eq(max(abs(corners%*%w)),delta*sum(abs(w)))
  eq(max(abs(corners%*%(w/sum(abs(w))))),delta)
}
cat("S2.5. Average, difference, unequal weights and one coordinate checked against every vertex.\n")

RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(26090920)
B <- 5000L
for (r in c(0,.5,.8)) {
  u <- numeric(B)
  noise <- matrix(0,B,2)
  H <- 0
  G <- matrix(0,2,2)
  drift <- c(0,0)
  hit <- matrix(FALSE,B,3)
  for (k in 1:20) {
    g <- (-1)^(k-1)*r
    X <- cbind(rnorm(B),rnorm(B))
    C <- 300*matrix(c(1,g,g,1),2)
    eta <- X%*%chol(C)
    u <- u+eta[,1]-g*eta[,2]
    H <- H+300*(1-r^2)
    noise <- noise+eta
    G <- G+C
    drift <- drift+C[,2]*g*(.12-delta)
    Gi <- solve(G)
    total <- G+diag(100,2)
    local.width <- sqrt((H+100)*(2*log(20)+log1p(H/100)))/H
    pooled.width <- sqrt((Gi%*%total%*%Gi)[1,1]*(2*log(20)+log(det(total/100))))
    mu <- drop(noise%*%Gi[,1])+delta
    hit <- hit | cbind(abs(delta+u/H)>delta+local.width,abs(mu)>delta+pooled.width,
                      abs(mu+sum(drift*Gi[,1]))>delta+pooled.width)
  }
  invisible(runif(B))
}
p <- colMeans(hit)
observed <- rbind(Local=rep(p[1],2),Pooled=p[2:3])
colnames(observed) <- c("Common","Drift")
eq(observed,c(.006,.0018,.006,.4516))
cat("S5.2. Rejection at the two boundary nulls.\n")
print(observed)
args <- commandArgs(trailingOnly=TRUE)
if (length(args)) {
  dd <- read.csv(file.path(args[1],"drift_comparisons.csv"))
  J <- dd$horizon*(dd$alternative-dd$delta)^2/2
  eq(dd$common_KL,J)
  eq(dd$drift_KL,J*(1-dd$rho^2))
  eq(dd$robust_power_envelope,pnorm(qnorm(dd$alpha)+sqrt(2*dd$drift_KL)))
  cat("S1.8. All plotted design settings agree with the fixed-horizon formula.\n")
}

fixed.scales <- c(.0125,.025,.05,.10)
satisfies <- pnorm(delta/fixed.scales)>.75
stopifnot(identical(satisfies,c(TRUE,TRUE,TRUE,FALSE)))
for (tau in fixed.scales) {
  n <- 20000
  v <- tau^2+1/n
  s <- sqrt(n+tau^(-2))/n
  left <- function(m) 2*pnorm((delta-m)/s)*dnorm(m,delta,sqrt(v))
  right <- function(m) 2*pnorm((delta-m)/s)*exp(dnorm(m,delta,1/sqrt(n),log=TRUE)+
        .5*(((delta-m)/s)^2-log1p(n*tau^2)))
  bound <- .5+integrate(left,0,delta,rel.tol=1e-11)$value
  eq(bound,.5+integrate(right,0,delta,rel.tol=1e-11)$value)
  if (pnorm(delta/tau)>.75) stopifnot(bound>1)
  limit <- 2*pnorm(delta/tau)-.5
  cat("S5.6. tau =",tau,", expectation lower bound at n =",n,":",bound,", limit",limit,"\n")
}
cat("At the study margin the three smaller fixed scales in S6 satisfy the sufficient condition. The default scale falls outside it.\n")
cat("These are lower bounds on expectations. No conclusion about a chosen cutoff follows.\n")

set.seed(398102)
B <- 20000L
times <- seq(2000,20000,by=2000)
noise <- matrix(rnorm(10*B),B,10)
means <- sweep(noise%*%outer(1:10,1:10,"<=")*sqrt(2000),2,times,"/")
z <- getextra("calibration")
shape <- function(k) sqrt((times+100)*(k+log1p(times/100)))/times
width <- list(Seq95=qnorm(.975)/sqrt(times),SeqAdjusted=z$affirmed/sqrt(times),
              finite=z$unconfirmed/sqrt(times),local=shape(log(400)),
              mixAff=shape(z$mix2),mix=shape(z$mix0))
width$localAff <- width$local
sched <- getextra("schedule")
stopifnot(nrow(sched)==140,nrow(z)==1)
for (k in seq_len(nrow(sched))) {
  row <- sched[k,]
  b <- row$beta
  nm <- row$method
  mu <- abs(b+means)
  hi <- row$outer.margin
  w <- width[[nm]]
  if (nm %in% c("mixAff","mix","SeqAdjusted","finite")) w <- pmax(w,(hi-delta)/2)
  out <- sweep(mu,2,w+delta,">")
  inn <- sweep(mu,2,hi-w,"<")
  if (row$lag.obs>0) {
    for (i in 10:3) {
      out[,i] <- out[,i]&out[,i-2]
      inn[,i] <- inn[,i]&inn[,i-2]
    }
    out[,1:2] <- inn[,1:2] <- FALSE
  }
  first <- rep(10L,B)
  for (i in 9:1) first[out[,i] | inn[,i]] <- i
  atStop <- cbind(seq_len(B),first)
  calc <- c(mean(out[atStop]),mean(inn[atStop]),mean(times[first]),
            mean((abs(b)<=delta & rowSums(out)>0) | (abs(b)>=hi & rowSums(inn)>0)),
            mean(abs(means[atStop])>w[first]))
  eq(calc,c(row$outward,row$inward,row$mean.n,row$false.ever,row$terminal.miss))
}
cat("S5.6. Five endpoints in all 140 rows verified. Terminal exclusion at zero:\n")
print(subset(sched,method=="Seq95"&beta==0,select=c(outer.margin,terminal.miss)))
cat("Exclusion if the last look is forced:",mean(abs(means[,10])>width$Seq95[10]),"\n")
at <- function(b) {
  vals <- subset(sched,outer.margin==.05 & beta==b)
  vals[match(c("local","localAff","mixAff","SeqAdjusted"),vals$method),]
}
q <- at(.075)
stopifnot(q$outward[2]<q$outward[1], q$outward[3]>q$outward[1],
          q$mean.n[1]>q$mean.n[4], at(.1)$mean.n[1]<at(.1)$mean.n[4])
eq(diff(q$outward[c(1,4)]),.23060)
eq(diff(q$outward[c(3,4)]),.01855)
print(q[,c("method","outward","mean.n")])

findgap <- function(n) {
  fn <- function(x) 2*pnorm(x)*exp(x^2/2)/sqrt(1+n/100)-20
  uniroot(fn,c(0,10),tol=1e-12)$root*sqrt(n+100)/n
}
inward <- function(w) {
  tauhit <- rep(Inf,B)
  for (j in 10:1) tauhit[abs(means[,j]+.025)<delta-w[j]] <- times[j]
  tauhit
}
p0 <- inward(width$local)
p1 <- inward(vapply(times,findgap,numeric(1)))
stopifnot(all(p1<=p0))
a <- cbind(is.finite(p0),is.finite(p1))
u <- pmin(cbind(p0,p1),max(times))
cmp <- subset(getextra("inward"),beta==.025)
cmp <- cmp[match(c("profile","TOSTE"),cmp$method),]
eq(colMeans(a),cmp$rate)
eq(colMeans(u),cmp$mean.n)
eq(cmp$diff[2],mean(a[,2]-a[,1]))
eq(cmp$se[2],sd(a[,2]-a[,1])/sqrt(B))
eq(cmp$diff.n[2],mean(u[,2]-u[,1]))
eq(cmp$se.diff.n[2],sd(u[,2]-u[,1])/sqrt(B))
eq(colMeans(a),c(.62830,.71295))
eq(colMeans(u),c(15300.8,13969.1))
eq(round(c(cmp$se[2]*1e4,cmp$se.diff.n[2]*10)),c(20,187))
cat("S5.6. Inward crossings and paired differences in probability and mean time.\n")
print(cmp)

set.seed(398103)
score <- numeric(B)
dec <- matrix(0,B,2)
for (i in 1:500) {
  score <- score+sqrt(40)*rnorm(B)
  H <- 40*i
  m <- cbind(delta+.005+score/H,delta+.005*floor(i/2)/i+score/H)
  dist <- abs(m)-delta
  cross <- dist^2*H^2/(H+100)>log(400)+log1p(H/100)
  keep <- dec==0 & cross
  dec[keep] <- sign(dist[keep])
}
cc <- getextra("competing_decisions")
eq(colSums(dec==1),cc$outward.first)
eq(colSums(dec== -1),cc$inward.first)
eq(colSums(dec==0),cc$none)
cat("S5.8. First decisions under the original interval match both rows.\n")
set.seed(670399)
B <- 40000L
score <- numeric(B)
out <- matrix(FALSE,B,3)
mu <- .025+c(.025,.030,.040)
for (i in 1:500) {
  score <- score+sqrt(40)*rnorm(B)
  H <- 40*i
  observed <- outer(score/H,mu,"+")
  out <- out | pmax(abs(observed)-delta,0)^2*H^2/(H+100) > log(400)+log1p(H/100)
}
eq(colSums(out),c(632,1413,8990))
cat("S5.8. Outward crossings under continued monitoring:",colSums(out),"\n")
