options(stringsAsFactors=FALSE)
csv <- function(n) read.csv(file.path(orig,paste0(n,".csv")))
dataR <- function(n) readRDS(file.path(orig,paste0(n,".rds")))
eq <- function(v,w,tol=2e-10) {
  v <- as.numeric(v); w <- as.numeric(w)
  if(length(v)!=length(w)||!identical(is.na(v),is.na(w))||
     any(abs(v-w)>tol*pmax(1,abs(w)),na.rm=TRUE))
    stop("Mismatch at ",deparse(sys.call())," first entries ",v[1]," / ",w[1])
}
check <- function(z,...) {
  stopifnot(nrow(z)==1L)
  exp <- c(...)
  for(k in names(exp)) eq(z[[k]],exp[[k]])
}
se <- function(x) sqrt(sum((x-mean(x))^2)/(length(x)*(length(x)-1)))
upper <- function(n,b) binom.test(n,b,alternative="less")$conf.int[2]
tr <- function(x,n) replace(x,is.na(x),n)
outcome <- function(x,n) {
  u <- !is.na(x); t <- tr(x,n); B <- length(x)
  stopifnot(all(x[u]>0 & x[u]<=n))
  c(crossing_rate=sum(u)/B,crossing_mcse=se(u),crossing_upper95=upper(sum(u),B),
    censored_fraction=sum(!u)/B,mean_truncated_n=sum(t)/B,mean_truncated_mcse=se(t),
    reps=B,horizon=n)
}
deltas <- function(x,y,n) {
  diff1 <- is.na(y)-is.na(x); diff2 <- tr(x,n)-tr(y,n)
  c(mean(diff1),se(diff1),mean(diff2),se(diff2))
}
grid <- expand.grid(n=c(40,1000,4000,8000,20000),sig=c(.5,1,2),
                   tau=c(.025,.1,.4),alpha=c(.01,.05),m=seq(-.4,.4,by=.001))
with(grid,{
  lam <- (sig/tau)^2
  V <- sig^2*(n+lam)/n^2
  r <- sqrt(V*log((1+n/lam)/alpha^2))
  inside <- abs(m)+r<.05
  outside <- abs(m)-r>.05
  lo <- m-r; hi <- m+r
  p <- pmin(.05,pmax(-.05,m))
  q <- ifelse(abs(m)>=.05,m,ifelse(m>=0,.05,-.05))
  logE <- function(z) .5*((m-z)^2/V-log1p(n/lam))
  stopifnot(all(outside==(logE(p)>-log(alpha))),all(inside==(logE(q)>-log(alpha))),
    all(inside==(lo>-.05 & hi<.05)),all(outside==(lo>.05 | hi < -.05)),!any(inside & outside))
})
for(m in c(-5,-3,3,5)/64) {
  r <- 1/64; d <- 4/64
  stopifnot(!(abs(m)-r>d),!(abs(m)+r<d),abs(abs(m)-d)^2/r^2-1==0)
}
n <- c(1000,4000)
V <- (n+100)/n^2
m <- .06+sqrt(V*log((1+n/100)*400))
E <- exp((m-.05)^2/(2*V))/sqrt(1+n/100)
stopifnot(all(round(E)==c(50,170)),all((E>100)==c(FALSE,TRUE)))
cat("Table 1,",nrow(grid),"grid points and four strict-contact cases. Example E =",format(E,digits=8),"\n")
z <- dataR("sequential_replicates")
sc <- csv("sequential_comparisons"); dp <- csv("sequential_paired")
stopifnot(nrow(sc)==150,nrow(dp)==120,identical(names(z$first),c("0","0.9")),
          identical(z$methods,unique(sc$method)),all(z$schedules==c(5,20,200)))
for (rho in names(z$first)) for (j in 1:5) for (s in 1:3) for (k in 1:5) {
  x <- z$first[[rho]][,j,s,k]
  ok <- !is.na(x)
  stopifnot(length(x)==3000,all(x[ok]%%(8000/z$schedules[s])==0))
  key <- function(t) t[t$rho==as.numeric(rho)&t$scenario==z$effect_names[j]&
                    t$looks==z$schedules[s]&t$method==z$methods[k],]
  check(key(sc),outcome(x,8000),median_n_among_crossings=median(x[ok]),
        beta1=z$effects[j,1],beta2=z$effects[j,2])
  if(k>1) {
    row <- key(dp)
    stopifnot(nrow(row)==1L,row$reference==z$methods[1])
    eq(unlist(row[7:10]),deltas(x,z$first[[rho]][,j,s,1],8000))
  }
}
cal <- csv("sequential_calibration")
stopifnot(all(cal$order_index==190498),all(cal$seed==26090951),
          pbinom(190497,200000,.951,lower.tail=FALSE)<=.001,
          pbinom(190496,200000,.951,lower.tail=FALSE)>.001)
stopifnot(max(sc$crossing_rate[sc$scenario %in% c("zero","boundary")])<.05)
cat("Figure 1 and S1 table. All 150 schedule summaries and 120 paired contrasts verified.\n")
b <- dataR("batching_replicates"); bs <- csv("batching_comparisons")
stopifnot(nrow(bs)==14, length(b)==7)
for(size in names(b)) for(i in 1:2) {
  a <- b[[size]]; x <- a[[i]]
  row <- bs[bs$batch_size==as.numeric(size)&bs$method==z$methods[i],]
  stopifnot(nrow(row)==1,all(na.omit(x)%%as.integer(size)==0))
  check(row,outcome(x,640)[c(1:2,5:8)],pooled_fixed_power=mean(a$pooled_final),
        retained_fraction=row$information/row$pooled_information,looks=640/as.numeric(size))
}
stopifnot(all(bs$information[bs$batch_size<=8]==0),min(bs$mean_truncated_n[bs$method==z$methods[1]])==
  bs$mean_truncated_n[bs$method==z$methods[1]&bs$batch_size==64])
cat("Figure S1. All 14 batching summaries verified.\n")

st <- dataR("stopping_efficiency_paths"); sm <- csv("stopping_efficiency")
dg <- csv("stopping_efficiency_diagnostics")
stopifnot(nrow(sm)==36L,nrow(dg)==3L,all(dg$coupled_decision_disagreements==0),
          max(dg$max_score_error,dg$max_log_e_error)<1e-9,st$horizon==6000)
for (g in names(st$records)) {
  a <- st$records[[g]]
  sp <- a$spec
  pt <- function(t) drop(sp$Q%*%(c(.06,.03)*c(cos(t),sin(t))))
  qstar <- if(g=="ellipsoid") {
    zz <- optimize(function(t)sum((pt(t)-sp$a)^2),c(-pi/2,pi/2),tol=1e-12)
    pt(zz$minimum)
  } else if(g=="singular_box") c(.05,-.05) else c(.05,0)
  eq(qstar,a$null_projection,1e-7)
  I <- drop(t(sp$a-qstar)%*%sp$H%*%(sp$a-qstar))/2
  eq(I,a$information)
  stopifnot(!anyNA(a$times),max(a$times)<6000,max(a$times)==a$last_cohort,
            a$last_cohort==dg$simulated_cohorts[dg$geometry==g])
  for(i in 1:2) for(k in 1:6) {
    x <- a$times[,k,i]
    y <- x*I/(-log(st$levels[k]))
    row <- sm[sm$geometry==g & sm$method==dimnames(a$times)[[3]][i]&sm$level==st$levels[k],]
    check(row,ratio=mean(y),ratio_mcse=se(y),information=I,mean_truncated_time=mean(x),
        median_time=median(x),time_mcse=se(x),censored=0)
  }
  r <- sm$ratio[sm$geometry==g]
  stopifnot(all(r[1:6]>r[7:12]), all(diff(r[1:6])<0), all(diff(r[1:6]/r[7:12])<0))
}
cat("Figure S2. All 36 means and uncertainties checked. No horizon censoring.\n")
ng <- dataR("near_margin_replicates")
nc <- csv("near_margin"); nd <- csv("near_margin_paired")
stopifnot(nrow(nc)==33,nrow(nd)==22,all(dim(ng$first)==c(5000,11,3)),
  identical(as.numeric(ng$times),unique(pmin(4e6,ceiling(100*1.02^(0:536))))))
for(i in 1:11) for(k in 1:3) {
  x <- ng$first[,i,k]
  stopifnot(all(x[!is.na(x)] %in% ng$times))
  pick <- function(t) t[t$scenario==names(ng$effects)[i]&t$method==ng$methods[k],]
  check(pick(nc),outcome(x,4e6),beta=unname(ng$effects[i]),gap=abs(unname(ng$effects[i]))-.05)
  if(k>1) {
    row <- pick(nd)
    stopifnot(nrow(row)==1)
    eq(unlist(row[3:6]),deltas(x,ng$first[,i,1],4e6))
  }
}
mx <- csv("near_margin_mean_path")
with(mx,{
  stopifnot(length(gap)==100)
  eq(mean_path_n*gap^2/(1+100/mean_path_n),log(400)+log1p(mean_path_n/100))
  eq(mean_path_n*gap^2/(2*log(1/gap)),normalized)
})
stopifnot(all(sign(nd$mean_n_difference[grepl("^gap_",nd$scenario)&nd$method=="Scale mixture"])==
              c(-1,-1,-1,1,1,1)))
cat("Figure S3 and Tables S2-S3. All 33 summaries, 22 contrasts and 100 mean-path roots verified.\n")
ad <- csv("adaptive_drift_kl")
stopifnot(ad$maximum_path_identity_error<1e-9,ad$reps==30000,ad$horizon_cohorts==30)
eq(ad$mean_log_likelihood_ratio-ad$mean_KL_compensator,ad$mean_difference)
cat("Adaptive identity, maximum absolute discrepancy",format(ad$maximum_path_identity_error),"\n")
