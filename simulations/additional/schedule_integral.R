options(digits=10, stringsAsFactors=FALSE)
path <- "results"
read_result <- function(name) read.csv(file.path(path,paste0(name,".csv")))
cal <- read_result("calibration")
pairs <- read_result("shape_pairs")
data <- read_result("schedule")
stopifnot(nrow(cal)==1, cal$M==100000, cal$idx==95311)
margin <- .05
beta <- .075
step <- 2000
n <- step*(1:10)
lambda <- 1/.1^2
mix <- function(cut) sqrt((n+lambda)*pmax(0,cut+log1p(n/lambda)))/n
widths <- list(SeqAdjusted=cal$affirmed/sqrt(n),mixAff=mix(cal$mix2),
               finite=cal$unconfirmed/sqrt(n),mix=mix(cal$mix0))
rule <- function(N) {
  A <- matrix(0,N,N)
  j <- seq_len(N-1)
  A[cbind(j,j+1)] <- j/sqrt(4*j*j-1)
  e <- eigen(A+t(A),symmetric=TRUE)
  list(x=e$values,w=2*e$vectors[1,]^2)
}
integrate_path <- function(w,affirm,g) {
  states <- if (affirm) 9L else 1L
  mass <- matrix(0,1,states)
  mass[1,1] <- 1
  X <- 0
  out <- inn <- en <- 0
  for (k in seq_along(n)) {
    en <- en + step*sum(mass)
    O <- margin+w[k]
    I <- max(0,margin-w[k])
    limits <- (c(-O,-I,I,O)-beta)*(k*sqrt(step))
    bound <- 12*sqrt(k)
    grid <- seq(-bound,bound,length.out=1+ceiling(2*bound/9))
    breaks <- sort(unique(c(grid,limits[abs(limits)<bound])))
    half <- diff(breaks)/2
    mid <- breaks[-1]-half
    x <- c(outer(g$x,half)+rep(mid,each=length(g$x)))
    wt <- c(outer(g$w,half))
    trans <- (dnorm(outer(x,X,"-")) %*% mass)*wt
    m <- beta+x/(k*sqrt(step))
    alert <- as.integer(abs(m)>O)+2L*as.integer(abs(m)<I)
    keep <- matrix(0,length(x),states)
    for (z in 0:(states-1)) {
      stop_now <- alert>0 & (!affirm | alert==z%/%3)
      out <- out+sum(trans[stop_now & alert==1,z+1])
      inn <- inn+sum(trans[stop_now & alert==2,z+1])
      for (a in 0:2) {
        i <- !stop_now & alert==a
        col <- if (affirm) 1+3*(z%%3)+a else 1
        keep[i,col] <- keep[i,col]+trans[i,z+1]
      }
    }
    mass <- keep
    X <- x
    stopifnot(abs(sum(mass)+out+inn-1)<1e-10)
  }
  c(outward=out,inward=inn,unresolved=sum(mass),mean.n=en)
}
run <- function(N) {
  g <- rule(N)
  t(vapply(names(widths),function(id)
    integrate_path(widths[[id]],id %in% c("SeqAdjusted","mixAff"),g),numeric(4)))
}
coarse <- run(24L)
fine <- run(36L)
err <- max(abs(fine-coarse))
stopifnot(err<1e-6)
cat("Conditional on the saved cutoffs at beta = .075 and a single margin.\n")
cat("Largest absolute change from 24 to 36 nodes per piece, including mean observations:",err,"\n")
print(fine)
contrast <- function(finite,gaussian,lag) {
  pick <- function(id) subset(data,outer.margin==margin & beta==.075 & method==id)
  f <- pick(finite)
  g <- pick(gaussian)
  original <- subset(pairs,outer.margin==margin & beta==.075 & lag.obs==lag)
  stopifnot(nrow(f)==1,nrow(g)==1,nrow(original)==1,
            abs(f$outward-g$outward-original$diff.out)<1e-10,
            abs(f$mean.n-g$mean.n-original$diff.n)<1e-8)
  diff <- fine[finite,]-fine[gaussian,]
  data.frame(lag.obs=lag,measure=c("outward","mean.n"),
             simulated=c(original$diff.out,original$diff.n),
             paired.MCSE=c(original$se.out,original$se.n),
             integrated=unname(diff[c("outward","mean.n")]))
}
cmp <- rbind(contrast("mixAff","SeqAdjusted",4000),contrast("mix","finite",0))
cat("Finite mixture minus calibrated Gaussian. Outward differences are in probability units.\n")
print(cmp,row.names=FALSE)
stopifnot(all(sign(cmp$integrated)==sign(cmp$simulated)),
          all(round(-100*c(cmp$integrated[1],cmp$simulated[1]))==2),
          cmp$integrated[2]<0,cmp$integrated[4]>0)
cat("The two estimates of the outward gap with affirmation both round to two percentage points.\n")
