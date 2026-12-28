options(stringsAsFactors=FALSE,digits=15)
RNGkind("Mersenne-Twister","Inversion","Rejection")
dir.create("results",showWarnings=FALSE)
writeResult <- function(x,file) write.csv(x,file.path("results",paste0(file,".csv")),row.names=FALSE)
se <- function(x) sd(x)/sqrt(length(x))
margin <- .05
alpha <- .05
lambda <- 100
radius <- function(n,v=1) sqrt(v*(n+100*v)*(2*log(20)+log1p(n/(100*v))))/n

B <- 20000L
set.seed(398103)
S <- numeric(B)
first <- matrix(0L,B,2)
out.ever <- in.ever <- matrix(FALSE,B,2)
for(k in seq_len(500)) {
 S <- S + rnorm(B)
 info <- 40*k
 m <- outer(margin+S*sqrt(40)/info,c(.005,.005*floor(k/2)/k),"+")
 gap <- abs(m)-margin
 out <- gap>radius(info); inn <- gap< -radius(info)
 stopifnot(!any(out&inn))
 first[first==0 & out] <- 1L
 first[first==0 & inn] <- -1L
 out.ever <- out.ever | out
 in.ever <- in.ever | inn
}
counter <- data.frame(deviation=c("constant +.005","0 and +.005 alternating"),paths=B,
   outward.first=colSums(first==1),inward.first=colSums(first== -1),none=colSums(first==0),
   outward.ever=colSums(out.ever),either.ever=colSums(in.ever|out.ever))
stopifnot(all(counter$inward.first>0),all(rowSums(counter[,3:5])==B))
print(counter)
writeResult(counter,"competing_decisions")

root <- uniroot(function(v)radius(2,v)-margin,c(1e-15,1),tol=1e-14)$root
prob <- function(v,kind) {
 r <- radius(2,v)
 x <- pnorm(-sqrt(2)*r)
 switch(kind,point=2*x,
   outward=x+pnorm(-sqrt(2)*(2*margin+r)),
   inward=ifelse(r<margin,x-pnorm(-sqrt(2)*(2*margin-r)),0))
}
quad <- function(f,a,b)integrate(f,a,b,abs.tol=1e-12,rel.tol=1e-12,subdivisions=2000L)$value
integrate1 <- function(kind) {
 fn <- function(z)2*dnorm(z)*prob(z*z,kind)
 quad(fn,0,sqrt(root))+quad(fn,sqrt(root),Inf)
}
integrate2 <- function(kind) {
 fn <- function(p)prob(qchisq(p,1),kind)
 q <- pchisq(root,1)
 quad(fn,0,q)+quad(fn,q,1)
}
key <- c("point","outward","inward")
calc <- sapply(key,integrate1)
alt <- sapply(key,integrate2)
stopifnot(max(abs(calc-alt))<1e-10,round(calc[[1]],4)==.1334)
plugin <- data.frame(event=c(key,"either"),probability=c(calc,sum(calc[2:3])),
     second.integral=c(alt,sum(alt[2:3])))
writeResult(plugin,"plugin_boundary")
print(plugin)

N <- 1000
D <- log1p(N/100)
q <- (N*(.15-.05))^2/(N+100)
ex <- data.frame(mixture=c("cohortwise efficient","pooled efficient","pooled full score"),
          determinant=c(D,D,2*D),quadratic=q)
ex$e <- exp((ex$quadratic-ex$determinant)/2)
ex$reject <- ex$e>20
stopifnot(ex$reject[1],ex$reject[2],!ex$reject[3])
print(ex)
writeResult(ex,"pooled_example")
