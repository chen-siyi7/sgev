load_csv <- function(root,file) read.csv(file.path(root,paste0(file,".csv")))
asrep <- function(file) load_csv(orig,file)
asnew <- function(file) load_csv(added,file)
a <- asrep("drift_comparisons")
rates <- function(n,m)subset(a,rho==.8 & scenario==n & method==m)$crossing_rate
pooled <- "Pooled common-model mixture"
local <- "Local mixture"
drift <- vapply(c(pooled,local),function(m)
 vapply(c("Common boundary null","Matched drift null","Common alternative"),rates,numeric(1),m=m),numeric(3))
stopifnot(max(abs(c(drift)-c(.0018,.4516,.9632,.006,.006,.6508)))<1e-12)
print(drift)
b <- subset(asnew("variance_scale"),rho==0&beta==.075)
calc <- function(m,col) b[b$method==m,col]
stopifnot(round(calc("pilot120","mean.n.with.pilot"))==16428,round(calc("pilot480","mean.n.with.pilot"))==15362,
          round(calc("uiScore","unresolved")*100,1)==64.6,
          round(calc("scale05","mean.n"))==12107,calc("scale025","outward")==.786)
m <- subset(b,method %in% c("scale05","scale025","scale0125","known"))
stopifnot(m$method[which.min(m$mean.n)]=="scale05",m$method[which.max(m$outward)]=="scale025")
print(b[b$method %in% c("pilot120","pilot480","uiScore","internal12","scale025","scale05"),c("method","outward","unresolved","mean.n","mean.n.with.pilot")])
x <- load_csv(focus,"grouping_fixed_end")
z <- subset(asrep("batching_comparisons"),method=="Local mixture")
stopifnot(max(abs(x$H-z$information[match(x$cohort,z$batch_size)]))<1e-9)
for(j in which(x$H>0)){
 H <- x$H[j]
 l <- function(g) -.5*log(1+H/100)+.5*H^2*g^2/(H+100)-log(20)
 r <- uniroot(l,c(0,5),tol=1e-14)$root
 missed <- integrate(function(v)dnorm(v,.35,1/sqrt(H)),-.05-r,.05+r,rel.tol=1e-11)$value
 stopifnot(abs(1-missed-x$fixed_n640[j])<1e-10)
}
cat("All 7 grouping designs and 5 nontrivial exact one-look probabilities matched.\n")
RNGkind("Mersenne-Twister","Inversion","Rejection")
set.seed(670399)
B <- 40000L
S <- numeric(B)
mu <- c(.050,.055,.065)
anyOut <- matrix(FALSE,nrow=B,ncol=3)
for(j in 1:500) {
  S <- S+rnorm(B)*sqrt(40)
  h <- 40*j
  edge <- .05*h + sqrt((h+100)*log(400*(1+h/100)))
  for(k in seq_len(3)) anyOut[,k] <- anyOut[,k] | S > edge-h*mu[k] | S < -edge-h*mu[k]
}
print(colSums(anyOut))
z <- subset(load_csv(focus,"reference_tolerance"),a==.025)
stopifnot(all(colSums(anyOut)==c(632,1413,8990)),
          all(colMeans(anyOut)==z$everWrong[match(mu,round(z$truth,3))]))
cat("Section S5.8 matched using the running score at both margins.\n")
