options(stringsAsFactors=FALSE)
loadtab <- function(f) read.csv(paste0("results/", f, ".csv"))
pr <- function(p) sub("^0\\.",".",sprintf("%.4f",p+1e-12))
time <- function(n) sprintf("%.0f",floor(n+.5))
row <- function(...) paste0(paste(c(...), collapse=" & ")," \\\\")
put <- function(z,file) writeLines(z,paste0("results/",file,".tex"))
one <- function(data,beta,field) {
  x <- data[data$beta==beta,field]
  stopifnot(length(x)==1, is.finite(x))
  x
}
sel <- function(d,b,f) pr(one(d,b,f))
nm <- function(d,b) time(one(d,b,"mean.n"))
schedule <- loadtab("schedule")
v <- loadtab("variance_scale")
variation <- loadtab("variation")
for (data in list(v,variation,schedule)) {
 stopifnot(all(abs(data$inward+data$outward+data$unresolved-1)<1e-10),
           all(data$false.first<=data$false.ever),all(data$mean.n<=20000),
           all(data$false.ever>=data$false.lower & data$false.ever<=data$false.upper),
           all(data$reps==20000))
}
rows <- character()
labels <- c(local="Local mixture",localAff="Local, affirmed",Seq95="SeqSGPV, 95\\%",
      SeqAdjusted="Adjusted, affirmed",finite="Finite, no affirmation",
      mixAff="Finite mixture, affirmed",mix="Finite mixture, no affirmation")
for (hi in c(.05,.07)){
 rows <- c(rows, if (hi==.05) "\\multicolumn{7}{l}{Single margin ($b=.05$)}\\\\"
   else "\\midrule\n\\multicolumn{7}{l}{PRISM ($b=.07$)}\\\\")
 for (s in names(labels)) {
   d <- schedule[schedule$outer.margin==hi & schedule$method==s,]
   rows <- c(rows,row(labels[s],sel(d,.05,"false.ever"),sel(d,.07,"false.ever"),
     sel(d,.025,"inward"),sel(d,.075,"outward"),nm(d,.075),nm(d,.1)))
 }
}
put(rows,"S4")
vv <- c(known="Known, .05",known04="Known, .04",pilot30="Pilot, $q=30$",
 pilot120="Pilot, $q=120$",pilot480="Pilot, $q=480$",uiScore="Score alone",
 uiRSS="Score and residuals",
 internal3="Internal, $J=3$",internal12="Internal, $J=12$")
tt <- c(scale0125="$.0125$",scale025="$.025$",scale05="$.05$",known="$.10$",grid="Equal mixture")
for (study in c("S5","S6")){
 labels <- if (study=="S5") vv else tt
 rows <- character()
 for (rho in c(0,.8)){
   rows <- c(rows,if (rho==0) "\\multicolumn{7}{l}{$|\\rho|=0$}\\\\"
     else "\\midrule\n\\multicolumn{7}{l}{$|\\rho|=.8$}\\\\")
   for (s in names(labels)) {
     d <- v[v$rho==rho & v$method==s,]
     rows <- c(rows,row(labels[s],sel(d,.05,"false.ever"),sel(d,.025,"inward"),nm(d,.025),
       sel(d,.075,"outward"),nm(d,.075),nm(d,.10)))
   }
 }
 put(rows,study)
}
labels <- c(plus="Positive",minus="Negative",alternating="Alternating",feedback="Previous sign")
rows <- character()
for (r in c(.005,.015)) {
 rows <- c(rows,if(r==.005) "\\multicolumn{7}{l}{$r=.005$}\\\\"
 else "\\midrule\n\\multicolumn{7}{l}{$r=.015$}\\\\")
 for (s in names(labels)) {
  d <- variation[variation$drift==s & variation$r==r,]
  vec <- function(beta,f) sapply(c("naive","center","all"),function(a)
     sel(d[d$method==a,],beta,f),USE.NAMES=FALSE)
  rows <- c(rows,row(labels[s],vec(.05,"false.ever"),vec(.10,"outward")))
 }
}
put(rows,"S7")
cat("All row, error and sample-size checks passed.\n")
