readtab <- function(n,p=added) read.csv(file.path(p,paste0(n,".csv")))
S <- readtab("schedule"); V <- readtab("variance_scale")
W <- readtab("variation"); U <- readtab("inward")
allclaims <- list()
put <- function(item,value,target,k=4) {
  k <- rep_len(k,length(target))
  stopifnot(length(value)==length(target))
  display <- sign(value)*floor(abs(value)*10^k+.500000001)/10^k
  if(!all(abs(display-target)<1e-10)) {
    print(cbind(value,target,display));stop("Mismatch in ",item)
  }
  allclaims[[item]] <<- data.frame(claim=item,position=seq_along(value),recomputed=unname(value),
                                  printed=target,decimals=k,matched=TRUE)
}
seqrow <- function(rule,b,h=.05) S[S$outer.margin==h&S$method==rule&S$beta==b,]
vr <- function(rule,b=.075,rho=0) V[V$rho==rho&V$beta==b&V$method==rule,]
wt <- function(d,b,m) W[W$drift==d&W$beta==b&W$method==m&W$r==.015,]
P <- readtab("paired_decisions_summary",orig)
f <- max(P$false_ever)
put("S5.3 largest any false and MCSE",c(f,sqrt(f*(1-f)/4999)),c(.0222,.0021))
put("S4.11 two-observation plug-in example",readtab("plugin")$point.false[1],.1334)
cc <- readtab("calibration")
stopifnot(cc$M==1e5,cc$idx==95311,pbinom(cc$idx-1,cc$M,.951,lower.tail=FALSE)<=.001)
put("S5.6 calibrated widths",c(cc$affirmed,cc$unconfirmed),c(2.12194,2.57628),5)
put("S5.6 terminal point probabilities",c(seqrow("Seq95",0)$terminal.miss,seqrow("Seq95",0,.07)$terminal.miss),c(.0380,.0452))
put("4.3 single margin and PRISM",
 c(seqrow("Seq95",.05)$false.ever,seqrow("SeqAdjusted",.05)$false.ever,seqrow("local",.05)$false.ever,
   seqrow("Seq95",.05,.07)$false.ever),c(.0699,.0471,.0068,.0364))
a <- seqrow("SeqAdjusted",.075); b <- seqrow("SeqAdjusted",.10)
put("4.3 outward at .075",c(a$outward,seqrow("local",.075)$outward),c(.8641,.6335))
put("4.3 mean time at .10",c(b$mean.n,seqrow("local",.1)$mean.n,seqrow("localAff",.1)$mean.n),c(7276,5314,9397),0)
put("S4 note paired changes and errors",c(a$diff.out,a$se.out,a$diff.n,a$se.n,b$diff.n,b$se.n),
 c(.2306,.0030,-2133,29,1962,14),c(4,4,0,0,0,0))
put("S4 maximum standard error",sqrt(.25/19999),.00354,5)
i <- U[U$beta==.025&U$method=="TOSTE",];j <- U[U$beta==.025&U$method=="profile",]
put("S5.6 inward comparison",c(i$rate,j$rate,i$diff,i$se,i$mean.n,j$mean.n,
  U$rate[U$beta==.05&U$method=="TOSTE"],U$rate[U$beta==.05&U$method=="profile"]),
  c(.7130,.6283,.0847,.0020,13969,15301,.0054,.0027),c(4,4,4,4,0,0,4,4))
put("S5.7 mean variance bounds",c(readtab("pilot")$mean.U,readtab("internal")$mean.U),
    c(2.007,1.381,1.168,1.394,1.174),3)
ids <- c("known","known04","pilot120","pilot480","uiScore","internal12","grid")
put("4.3 variance and scale probabilities",sapply(ids,function(i)vr(i)$outward),
 c(.6966,.6716,.4459,.5661,.3544,.5614,.7472))
put("4.3 variance and scale times",sapply(ids[-2],function(i)vr(i)$mean.n),
 c(12870,16306,14880,17236,14933,12620),0)
put("S5.7 480-df total",vr("pilot480")$mean.n.with.pilot,15362,0)
put("S5.7 working scale .5, 1 and 2",sapply(c("uiRSSlo","uiRSS","uiRSShi"),function(i)vr(i)$outward),
 c(.0918,.2095,.1687))
put("4.3 high correlation scale comparison",c(vr("grid",rho=.8)$outward,vr("known",rho=.8)$outward),c(.2535,.2633))
for(i in c("pilot120","grid")) {
 a <- vr(i)
 put(paste("S5-S6 paired changes and errors",i),c(a$diff.out,a$se.out,a$diff.n,a$se.n),
   if(i=="grid") c(.0507,.0017,-250,16) else c(-.2507,.0031,3436,33),c(4,4,0,0))
}
ids <- c("scale0125","scale025","scale05","known")
stopifnot(which.max(sapply(ids,function(i)vr(i)$outward))==2,
          which.min(sapply(ids,function(i)vr(i)$mean.n))==3)
a <- wt("plus",.05,"naive"); b <- wt("plus",.05,"center")
put("4.3 and S7 shift and binomial limits",c(a$false.ever,b$false.ever,a$false.lower,
     a$false.upper,b$false.lower,b$false.upper),c(.2268,.0153,.2210,.2326,.0136,.0171))
ids <- c("naive","center","all")
put("4.3 negative shift",sapply(ids,function(i)wt("minus",.10,i)$outward),c(.9683,.4427,.0360))
put("S5.8 inward and alternating",c(sapply(ids,function(i)wt("plus",0,i)$inward),
     wt("alternating",0,"center")$inward),c(.9662,.4168,0,.9312))
R <- sqrt(20100*log(400*201))/20000
stopifnot(R+.03>.05)
put("S5.8 radius at 500",R,.024,3)
put("S5.6 calibrated mixture shapes",c(cc$mix0,cc$mix2),c(2.36721,-.10237),5)
sp <- readtab("shape_pairs")
wk <- function(h,b,g)sp[sp$outer.margin==h & sp$beta==b & sp$lag.obs==g,]
q <- wk(.05,.075,4000); stopifnot(nrow(q)==1)
put("S5.6 with affirmation, paired",c(q$diff.out,q$se.out,q$diff.n,q$se.n),
    c(-.01855,.00109,-373.1,11.1),c(5,5,1,1))
q <- wk(.05,.075,0)
put("S5.6 without affirmation, paired",c(q$diff.out,q$se.out,q$diff.n,q$se.n),
    c(-.03565,.00137,130,13.1),c(5,5,1,1))
put("4.3 and S5.6 finite mixture",c(seqrow("mixAff",.05)$false.ever,seqrow("mixAff",.075)$outward,
     seqrow("mix",.075)$outward,seqrow("finite",.075)$outward),c(.0469,.8455,.8364,.8720))
put("4.3 calibrated mean times",c(seqrow("mixAff",.075)$mean.n,seqrow("SeqAdjusted",.075)$mean.n),c(12413,12786),0)
pd <- readtab("plugin_boundary")
put("S4.11 practical boundary by direction",pd$probability[2:4],c(.12336,.00048,.12384),5)
put("3.2 direct substitution",pd$probability[4],.1238)
ce <- readtab("competing_decisions")
put("S5.8 competing directions",as.vector(t(as.matrix(ce[,3:5]))),
    c(720,30,19250,475,53,19472),0)
pv <- readtab("pooled_example")
put("S5.2 and 4.2 determinant example",pv$e,c(28.40,28.40,8.56),2)
or <- readtab("drift_comparisons",orig)
rr <- or[or$scenario=="Common alternative" & or$rho==0,]
put("4.2 observed crossings at zero correlation",rr$crossing_rate[1:2],c(.9908,.9652))
env <- new.env()
sys.source(file.path(root,"R/core.R"),env)
g <- env$joint_geometry(diag(1000,2)); h <- env$joint_geometry(matrix(1000,1))
full <- exp(.5*(.1^2/g$V[1,1]-g$D))
eff <- exp(.5*(.1^2/h$V[1,1]-h$D))
stopifnot(max(abs(c(eff,eff,full)-pv$e))<1e-9)
d <- do.call(rbind,allclaims)
write.csv(d,file.path(auditDir,"claims.csv"),row.names=FALSE)
cat(nrow(d),"numerical checks on examples, text and table notes passed.\n")
