for (f in c("core.R","api.R","scalar.R")) source(file.path(root,"R",f))
sys.source(file.path(root,"tests","scalar.R"), envir = new.env())
fit_two <- function(H,s) sgev_fit(sgev_update(sgev_start(2,1:2),H,s))
unresolved <- function(fit,c) {
  x <- sgev_contrast(fit,c)
  stopifnot(x$decision=="unresolved", is.na(x$sgpv),
            x$interval["lower"] == -Inf, x$interval["upper"] == Inf,
            all(abs(x$log_evalues + fit$D/2) < 1e-12))
}
fit <- fit_two(diag(c(10000,0)),c(3500,0))
unresolved(fit,c(0,1))
unresolved(fit,c(1,1))
stopifnot(contrast_variance(fit,c(0,1))==0,
          sgev_contrast(fit,c(1,0))$decision=="non-negligible")
for (s in c(0,3500)) {
  duplicate <- fit_two(matrix(10000,2,2),rep(s,2))
  for (c in list(c(1,-1),c(1,0),c(0,1))) unresolved(duplicate,c)
  avg <- sgev_contrast(duplicate,c(.5,.5))
  stopifnot(abs(avg$interval['center']-s/20000)<1e-12,
            avg$decision==if(s==0) "negligible" else "non-negligible")
}
full <- fit_two(diag(c(10000,10000)),c(3500,-3500))
stopifnot(sgev_contrast(full,c(1,-1),margin=.10)$decision=="non-negligible")
cat("Unidentified directions have unbounded intervals. The duplicate-column average and an estimable difference passed both geometry and decision checks.\n")

H <- diag(c(1,0))
a <- c(0,.2)
z <- c(0,0)
stopifnot(max(abs(a))>.05,all(H%*%(a-z)==0))
for (v in c(.5,1,2)) for (u in v*c(1,1.25,2)) {
  r <- sgev_scalar(0,0,sigma=sqrt(u))
  stopifnot(r$decision=="unresolved",r$log_out==0,r$log_in==0)
  for (s in c(-1,0,1)) {
    stopifnot(joint_log_e(H,c(s,0),a,sigma=sqrt(u))==
              joint_log_e(H,c(s,0),z,sigma=sqrt(u)))
  }
  for (h in c(1,40)) {
    d <- .025
    I0 <- h*d^2/(2*v)
    n <- 1e11
    rate <- function(q) sgev_scalar(n*h*(.05+d),n*h,sigma=sqrt(q))$log_out/n
    stopifnot(abs(rate(v)/I0-1)<1e-5,
              abs(rate(u)/(I0*v/u)-1)<1e-5,
              abs(rate(v)/rate(u)-u/v)<1e-5)
  }
}
cat("The matched means agree at zero distance. At positive distance the mean-path rates agree with Section S4.10.\n")
