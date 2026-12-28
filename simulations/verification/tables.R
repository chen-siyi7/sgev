rc <- function(p,n) read.csv(file.path(p,paste0(n,".csv")),stringsAsFactors=FALSE)
tab <- lapply(1:7,function(i) character(0))
line <- function(...) paste(...,sep=" & ")
p4 <- function(x) sub("^0[.]",".",sprintf("%.4f",floor(x*1e4+.50000001)/1e4))
n0 <- function(x) sprintf("%.0f",floor(x+.5+1e-9))
d <- rc(orig,"sequential_paired")
d <- d[d$scenario=="moderate"&d$rho==.9,]
tab[[1]] <- with(d,line(looks,method,sprintf("%.3f",crossing_difference),
  sprintf("%.3f",crossing_difference_mcse),n0(mean_n_difference),n0(mean_n_difference_mcse)))
d <- rc(orig,"near_margin")
d <- d[d$null,]
tab[[2]] <- with(d,line(sprintf("%.2f",beta),method,sprintf("%.4f",crossing_rate),
  sprintf("%.4f",crossing_upper95)))
d <- rc(orig,"near_margin_paired")
d <- d[startsWith(d$scenario,"gap_"),]
tab[[3]] <- with(d,line(sub("^gap_","",scenario),method,sprintf("%.3f",power_difference),
   sprintf("%.4f",power_mcse),n0(mean_n_difference),n0(mean_n_mcse)))
sch <- rc(added,"schedule")
v <- rc(added,"variance_scale")
w <- rc(added,"variation")
get1 <- function(t,f,b) {
  z <- t[t$beta==b,f]
  stopifnot(length(z)==1L)
  if(f=="mean.n") n0(z) else p4(z)
}
labs <- c("Local mixture","Local, affirmed","SeqSGPV, 95\\%","Adjusted, affirmed","Finite, no affirmation",
          "Finite mixture, affirmed","Finite mixture, no affirmation")
ids <- c("local","localAff","Seq95","SeqAdjusted","finite","mixAff","mix")
for (h in c(.05,.07)) for(i in seq_along(ids)) {
  z <- sch[sch$method==ids[i] & sch$outer.margin==h,]
  tab[[4]] <- c(tab[[4]],line(labs[i],get1(z,"false.ever",.05),get1(z,"false.ever",.07),
       get1(z,"inward",.025),get1(z,"outward",.075),get1(z,"mean.n",.075),get1(z,"mean.n",.1)))
}
labs <- list(c("Known, .05","Known, .04","Pilot, $q=30$","Pilot, $q=120$","Pilot, $q=480$",
               "Score alone","Score and residuals","Internal, $J=3$","Internal, $J=12$"),
             c("$.0125$","$.025$","$.05$","$.10$","Equal mixture"))
ids <- list(c("known","known04","pilot30","pilot120","pilot480","uiScore","uiRSS","internal3","internal12"),
            c("scale0125","scale025","scale05","known","grid"))
for (j in 1:2) for(r in c(0,.8)) for(i in seq_along(ids[[j]])) {
  z <- v[v$rho==r & v$method==ids[[j]][i],]
  tab[[4+j]] <- c(tab[[4+j]],line(labs[[j]][i],get1(z,"false.ever",.05),
    get1(z,"inward",.025),get1(z,"mean.n",.025),get1(z,"outward",.075),
    get1(z,"mean.n",.075),get1(z,"mean.n",.1)))
}
labs <- c("Positive","Negative","Alternating","Previous sign")
for(r in c(.005,.015)) for(i in 1:4) {
  z <- w[w$r==r & w$drift==c("plus","minus","alternating","feedback")[i],]
  fetch <- function(f,b) vapply(c("naive","center","all"),function(m)get1(z[z$method==m,],f,b),character(1))
  tab[[7]] <- c(tab[[7]],paste(c(labs[i],fetch("false.ever",.05),fetch("outward",.1)),collapse=" & "))
}
counts <- c(4,2,4,6,6,6,6)
stopifnot(all(lengths(tab)==c(12,9,12,14,18,10,8)),sum(counts*lengths(tab))==414)
for(i in 1:7) {
  withBreak <- paste0(tab[[i]]," \\\\")
  if(i>=4) {
    add <- readLines(file.path(added,paste0("S",i,".tex")))
    stopifnot(identical(withBreak,grep(" & ",add,value=TRUE,fixed=TRUE)))
  }
  writeLines(withBreak,file.path(auditDir,paste0("S",i,"-rows.tex")))
}
write.csv(data.frame(table=paste0("S",1:7),rows=lengths(tab),
   estimates_and_errors=counts*lengths(tab)),
   file.path(auditDir,"table_counts.csv"),row.names=FALSE)
cat("Tables S1-S7. Generated 83 rows with 414 numeric entries.\n")
