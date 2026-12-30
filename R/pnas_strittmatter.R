# Reproduction of Strittmatter, Sunde & Zegners (2020), PNAS 117(44):27255-27261, from their replication package
# (doi:10.7910/DVN/DZC0MT, CC0): 0_data_preparation.do, and Table SI 1 and Figures 1b, 2a and 4a of 1_basline_results.do.
# Then the same equation with other period controls, to see how much the fall after 45 depends on them.
#
# Usage: Rscript R/pnas_strittmatter.R DATA_DIR [file=baseline_data_alliot.dta] [out=intermediate]
# Writes OUT/pnas_strittmatter_{check,coef,periods,cohorts,fig4_rise,fig4_height,tables}.csv
#
# One row per player and game. share = % of moves 10-100 that are at least as good as the engine's choice.
#   share = player + cubic age (or 10-year bands, 35-44 = reference) + 4 periods + white + moves + depth
# Player effects absorb the birth cohort, so inside a player age and calendar year advance together. Only the
# period dummies tell them apart, so the fall from 45 to 65 (part 3) and the split between cohorts and periods (part 4)
# are repeated with narrower groups. What does not depend on the grouping is the bend: how much worse the slope is after 45.
suppressPackageStartupMessages({library(data.table); library(haven)}); setDTthreads(4)
a <- commandArgs(TRUE); dir <- a[1]; file <- if(length(a)>1) a[2] else "baseline_data_alliot.dta"; out <- if(length(a)>2) a[3] else "intermediate"

# ---- 0_data_preparation.do
keep <- c("X","color","White","Black","byear_white","byear_black","Date","move","move_quality","depth","player")
d <- as.data.table(zap_labels(zap_formats(read_dta(file.path(dir,file),col_select=any_of(keep)))))
w <- d$color=="White"
if(!"player"%in%names(d)) d[,player:=fifelse(w,White,Black)]
d[,byear:=as.numeric(fifelse(w,byear_white,byear_black))]
d[,`:=`(share=100*(move_quality>=0),high_error=as.numeric(move_quality< -1),log_mq=sign(move_quality)*log(abs(move_quality)+1))]
d[is.na(move_quality),high_error:=0]          # missing counts as no error, as in Stata
num <- function(x) suppressWarnings(as.numeric(x))
g <- d[,.(share=mean(share,na.rm=TRUE),high_error=mean(high_error),log_mq=mean(log_mq,na.rm=TRUE),depth=min(depth,na.rm=TRUE),mdepth=mean(depth,na.rm=TRUE),nmove=max(move),
          byear=byear[1],date=Date[1],white=as.numeric(color[1]=="White")),by=.(game_id=X,player)]
rm(d); g[,c("year","month","day"):=lapply(tstrsplit(date,".",fixed=TRUE,keep=1:3),num)]
g[,age:=year-byear]; g[byear==0,byear:=NA]; g[,total:=.N,by=player]
g[,ngames:=as.numeric(frank(list(year,fcoalesce(month,99),fcoalesce(day,99)),ties.method="min")),by=player]   # previous games; unknown dates last, as in Stata
n0 <- nrow(g); g <- g[nmove>=20&year>=1890&total>=5&!is.na(age)&(is.na(byear)|byear>=1836)&age>=12&age<=65&!is.na(share)]
wcs <- c("Alekhine, Alexander","Anand, Viswanathan","Botvinnik, Mikhail","Capablanca, Jose Raul","Carlsen, Magnus","Euwe, Max","Fischer, Robert James",
  "Karpov, Anatoly","Kasimdzhanov, Rustam","Kasparov, Garry","Khalifman, Alexander","Kramnik, Vladimir","Lasker, Emanuel","Petrosian, Tigran V",
  "Ponomariov, Ruslan","Smyslov, Vassily","Spassky, Boris V","Steinitz, William","Tal, Mihail","Topalov, Veselin")
g[,wc:=player%in%wcs]; z <- function(x) (x-mean(x))/sd(x); g[,`:=`(nm=z(nmove),dp=z(depth),dm=z(mdepth))]   # their code takes the lowest depth of the game; the article says the average

# ---- least squares with player effects; standard errors by game (theirs) and by player
ols <- function(d,X,y="share") {
  X <- as.matrix(X); p <- match(d$player,unique(d$player)); n <- tabulate(p); dm <- function(m) {m <- as.matrix(m); m-(rowsum(m,p)/n)[p,,drop=FALSE]}
  A <- dm(X); r <- dm(d[[y]]); q <- qr(A,tol=1e-9); k <- sort(q$pivot[seq_len(q$rank)]); A <- A[,k,drop=FALSE]; B <- solve(crossprod(A)); b <- drop(B%*%crossprod(A,r)); u <- drop(r-A%*%b)
  V <- function(id) {G <- uniqueN(id); S <- rowsum(A*u,id); B%*%crossprod(S)%*%B*G/(G-1)*(nrow(A)-1)/(nrow(A)-ncol(A)-length(n))}
  list(b=b,game=V(d$game_id),player=V(d$player),dropped=setdiff(colnames(X),colnames(A)),n=nrow(d))
}
cubic <- function(x) cbind(age=x$age,age2=x$age^2/10,age3=x$age^3/100)
bands <- function(x) cbind(a12_24=x$age<25,a25_34=x$age%between%c(25,34),a45_54=x$age%between%c(45,54),a55_65=x$age>=55)*1
steps <- function(x,cuts) {f <- findInterval(x$year,cuts); m <- sapply(sort(unique(f))[-1],function(v) (f==v)*1); colnames(m) <- paste0("p",sort(unique(f))[-1]); m}
four <- c(-Inf,1950,1980,2000); ctl <- function(x) cbind(white=x$white,nmove=x$nm,depth=x$dp)
tab <- function(m,f) data.table(model=m,term=names(f$b),estimate=f$b,se_game=sqrt(diag(f$game)),se_player=sqrt(diag(f$player)),n=f$n)

co <- rbindlist(lapply(c("all","champions","opponents"),function(s) {x <- switch(s,all=g,champions=g[(wc)],opponents=g[!(wc)])
  rbind(tab(paste(s,"cubic"),ols(x,cbind(cubic(x),steps(x,four),ctl(x)))),tab(paste(s,"bands"),ols(x,cbind(bands(x),steps(x,four),ctl(x)))))}))
co <- rbind(co,tab("all bands, log pawn loss",ols(g,cbind(bands(g),steps(g,four),ctl(g)),"log_mq")),tab("all bands, serious errors",ols(g,cbind(bands(g),steps(g,four),ctl(g)),"high_error")),
  tab("all bands, no periods or depth",ols(g,cbind(bands(g),white=g$white,nmove=g$nm))),   # the version compared with our games (R/pnas_share_fit.R)
  tab("all bands, mean depth",ols(g,cbind(bands(g),steps(g,four),white=g$white,nmove=g$nm,depth=g$dm))))
fc <- ols(g,cbind(cubic(g),steps(g,four),ctl(g))); at <- cubic(data.frame(age=12:65)); peak <- (12:65)[which.max(at%*%fc$b[1:3])]

# ---- Figure 2a: local linear regression of share on birth year (Epanechnikov, bandwidth 9.2 as published)
ll <- function(x,y,at,h) sapply(at,function(v) {t <- (x-v)/(h*sqrt(5)); k <- pmax(1-t^2,0); coef(lm.wfit(cbind(1,x-v),y,k))[1]})  # Stata scales the kernel by sqrt(5)
f2 <- g[!is.na(byear),ll(byear,share,c(1870,1880,1970,1980,1990),9.2)]
ck <- data.table(quantity=c("player-games before restrictions","player-games","games","players","peak of the cubic","% optimal, born 1870","born 1880","born 1970","born 1980","born 1990"),
  published=c(50143,42636,24379,841,35,44,NA,52,NA,NA),here=c(n0,nrow(g),uniqueN(g$game_id),uniqueN(g$player),peak,round(f2,1)))
cat("\n1. Sample and headline figures\n"); print(ck)
cat("\n2. Table SI 1 (points of % optimal moves; reference 35-44)\n"); print(co[grepl("bands|cubic",model)&grepl("^a",term),.(model,term,estimate=round(estimate,4),se_game=round(se_game,4),se_player=round(se_player,4),n)])

# ---- the same equation with narrower periods; change from 45 to 65 along straight stretches 12-25-35-45-65
# With one dummy per year the straight-line part of age cannot be told apart from the calendar, so only bends are shown.
hin <- function(x) cbind(s12=pmin(x$age,25),s25=pmin(pmax(x$age-25,0),10),s35=pmin(pmax(x$age-35,0),10),s45=pmax(x$age-45,0))
lo <- min(g$year); sets <- list("no periods"=NULL,"4 periods (theirs)"=four,"20 years"=seq(1890,2010,20),"10 years"=seq(1890,2010,10),"5 years"=seq(1890,2010,5),"1 year"=lo:max(g$year))
pr <- rbindlist(lapply(names(sets),function(s) {f <- ols(g,cbind(hin(g),if(!is.null(sets[[s]])) steps(g,sets[[s]]),ctl(g)))
  one <- function(q,w) {j <- names(w); if(!all(j%in%names(f$b))) return(NULL); i <- match(j,names(f$b)); e <- function(V) sqrt(drop(w%*%V[i,i]%*%w)); data.table(periods=s,quantity=q,estimate=sum(w*f$b[i]),se_game=e(f$game),se_player=e(f$player))}
  rbind(if(s!="1 year") one("change 45 to 65",c(s45=20)),one("bend at 45, per 10 years",c(s45=10,s35=-10)))}))
cat("\n3. How much depends on the width of the periods (points of % optimal moves)\n"); print(pr[,.(periods,quantity,estimate=round(estimate,2),se_game=round(se_game,2),se_player=round(se_player,2))])
# ---- cohorts or periods? No player effects: cubic age + cohort steps + period steps, comparing the same dates every time
split <- function(cc,pc,lab) {nx <- function(m,l) {colnames(m) <- paste0(l,colnames(m)); m}
  X <- cbind(cubic(g),if(!is.null(pc)) nx(steps(g,pc),"P"),if(!is.null(cc)) nx(steps(data.frame(year=g$byear),cc),"C"),ctl(g)); A <- scale(X,scale=FALSE); q <- qr(A,tol=1e-9); k <- sort(q$pivot[seq_len(q$rank)]); A <- A[,k]
  B <- solve(crossprod(A)); y <- g$share-mean(g$share); b <- drop(B%*%crossprod(A,y)); u <- drop(y-A%*%b); V <- B%*%crossprod(rowsum(A*u,g$player))%*%B
  val <- function(l,cuts,to,from) {if(is.null(cuts)) return(c(NA,NA)); w <- setNames(numeric(length(b)),colnames(A)); for(j in 1:2) {n <- paste0(l,"p",findInterval(c(to,from)[j],cuts)); if(n%in%names(w)) w[n] <- w[n]+c(1,-1)[j]}; c(sum(w*b),sqrt(drop(w%*%V%*%w)))}
  C <- val("C",cc,1985,1905); Q <- val("P",pc,2010,1930); data.table(version=lab,cohort_1905_1985=C[1],se_cohort=C[2],period_1930_2010=Q[1],se_period=Q[2],r2=1-sum(u^2)/sum(y^2))}
th <- c(-Inf,1925,1950,1975); s <- function(a,b,w) c(-Inf,seq(a,b,w))
sp <- rbind(split(th,four,"4 cohorts, 4 periods (theirs)"),split(th,NULL,"cohorts only"),split(NULL,four,"periods only"),split(s(1860,1980,20),s(1910,2000,20),"20-year groups"),split(s(1860,1980,10),s(1900,2010,10),"10-year groups"),
  split(th,s(1900,2010,10),"4 cohorts, 10-year periods"),split(s(1860,1980,10),four,"10-year cohorts, 4 periods"))
cat("\n4. Rise in % optimal moves given to cohorts and to periods, by grouping\n"); print(cbind(sp[,1],round(sp[,2:5],1),r2=round(sp$r2,4)))
for(n in c("check","coef","periods","cohorts")) fwrite(list(check=ck,coef=co,periods=pr,cohorts=sp)[[n]],file.path(out,paste0("pnas_strittmatter_",n,".csv")))

# ---- Figure 4: one cubic per cohort (and per period), with player effects
# Their equation has a dummy per player and also a level per cohort. Every player has one cohort, so those levels are the
# level of whichever player is left out: only the shape of each curve is estimated, not its height (part 5b).
local({
  coh <- c("1836-1924","1925-1949","1950-1974","1975-1996"); cs <- c("a1","a2","a3"); sc <- function(a) {x <- (a-35)/10; cbind(a1=x,a2=x^2,a3=x^3)}
  grp <- function(v,cuts,l) {f <- findInterval(v,cuts); m <- outer(f,sort(unique(f)),"==")*1; colnames(m) <- paste0(l,sort(unique(f))); m}
  ix <- function(M,a) {o <- do.call(cbind,lapply(colnames(M),function(j) M[,j]*sc(a))); colnames(o) <- paste0(rep(colnames(M),each=3),"_",cs); o}
  des <- function(d,per) {P <- grp(d$year,four,"P")[,-1]; cbind(ix(grp(d$byear,th,"C"),d$age),if(per!="none") P,if(per=="shape") ix(P,d$age),ctl(d))}
  rise <- function(d,per,lab) {f <- ols(d,des(d,per)); w <- function(k,v=1) setNames(v*drop(sc(28)-sc(18)),paste0("C",k,"_",cs))
    con <- function(w) {i <- match(names(w),names(f$b)); c(sum(w*f$b[i]),sqrt(drop(w%*%f$game[i,i]%*%w)),sqrt(drop(w%*%f$player[i,i]%*%w)))}
    r <- rbind(t(sapply(1:4,function(k) con(w(k)))),con(c(w(4),w(1,-1)))); data.table(version=lab,cohort=c(coh,"latest minus earliest"),rise_18_28=r[,1],se_game=r[,2],se_player=r[,3])}
  big <- g[byear>=1975,.N,by=player][order(-N)][1:3,player]
  r <- rbind(rise(g,"shape","theirs (Fig 4a)"),rise(g,"steps","periods as steps only"),rise(g,"none","no periods"),rbindlist(lapply(big,function(b) rise(g[player!=b],"steps",paste("steps, without",b)))))
  cat("\n5a. Rise in % optimal moves from 18 to 28 inside a player, by cohort\n"); print(cbind(r[,1:2],round(r[,3:5],2)),nrows=100)
  X <- des(g,"shape"); f <- ols(g,X); g[,res:=share-drop(X[,names(f$b)]%*%f$b)]; h <- g[,.(eff=mean(res),n=.N,k=findInterval(byear[1],th)),by=player]
  h[,at30:=eff+sapply(k,function(j) sum(sc(30)*f$b[paste0("C",j,"_",cs)]))]
  hh <- h[,.(mean_height=weighted.mean(at30,n),lowest_player=min(at30[n>=100]),highest_player=max(at30[n>=100]),players_100=sum(n>=100)),keyby=.(cohort=coh[k])]
  cat("\n5b. Height of each curve at 30: average player, and what it would be with another reference player (100+ games)\n"); print(cbind(hh[,1],round(hh[,2:5],1)))
  fwrite(r,file.path(out,"pnas_strittmatter_fig4_rise.csv")); fwrite(hh,file.path(out,"pnas_strittmatter_fig4_height.csv"))
})

# ---- Tables SI 1 to SI 4 of the appendix, coefficient by coefficient: published (standard error by game) and here
# Left out: the cohort levels, which depend on the player left out, and the columns with interactions of SI 3 and SI 4.
local({
  z <- function(x) (x-mean(x))/sd(x); g[,`:=`(e1=z(ngames),lq=100*log_mq)]; g[,e2:=e1^2]; res <- list(); v <- list
  P <- function(x) cbind(p49=x$year<1950,p80=x$year%between%c(1980,1999),p00=x$year>=2000)*1
  cmp <- function(tab,col,f,pub) {k <- names(pub); d <- data.table(table=tab,column=col,term=k,published=sapply(pub,`[`,1),pub_se=sapply(pub,`[`,2),ours=unname(f$b[k]),our_se=unname(sqrt(diag(f$game))[k])); res[[length(res)+1]] <<- d}
  smp <- list(all=rep(TRUE,nrow(g)),champ=g$wc,opp=!g$wc)
  A <- list(all=v(age=c(1.67,.15),age2=c(-.36,.041),age3=c(.025,.0037),p49=c(1.24,.51),p80=c(-.54,.39),p00=c(.19,.59)),champ=v(age=c(1.68,.16),age2=c(-.36,.047),age3=c(.025,.0043),p49=c(1.12,.53),p80=c(-.45,.41),p00=c(.59,.61)),opp=v(age=c(1.44,.33),age2=c(-.29,.090),age3=c(.018,.0079),p49=c(1.48,.80),p80=c(-.78,.60),p00=c(-.60,.90)))
  B <- list(all=v(a12_24=c(-3.01,.29),a25_34=c(-.75,.21),a45_54=c(-.40,.27),a55_65=c(-1.40,.48),p49=c(.41,.49),p80=c(.26,.38),p00=c(2.28,.55)),champ=v(a12_24=c(-3.29,.32),a25_34=c(-.94,.26),a45_54=c(-.48,.33),a55_65=c(-1.36,.56),p49=c(.13,.51),p80=c(.45,.40),p00=c(2.88,.58)),opp=v(a12_24=c(-2.20,.49),a25_34=c(-.47,.34),a45_54=c(-.45,.47),a55_65=c(-1.84,.85),p49=c(.98,.79),p80=c(-.14,.58),p00=c(1.02,.85)))
  A2 <- list(all=v(age=c(1.74,.15),age2=c(-.37,.043),age3=c(.026,.0038),p49=c(-.58,.50),p80=c(-.45,.37),p00=c(-1.35,.54)),champ=v(age=c(1.91,.16),age2=c(-.42,.046),age3=c(.030,.0041),p49=c(-.25,.52),p80=c(-.82,.37),p00=c(-2.05,.55)),opp=v(age=c(1.25,.37),age2=c(-.24,.10),age3=c(.014,.0088),p49=c(-1.09,.91),p80=c(.093,.64),p00=c(-.13,.93)))
  B2 <- list(all=v(a12_24=c(-3.43,.28),a25_34=c(-.76,.20),a45_54=c(-.23,.27),a55_65=c(-1.31,.50),p49=c(-1.35,.48),p80=c(.30,.35),p00=c(.62,.50)),champ=v(a12_24=c(-3.75,.31),a25_34=c(-.72,.23),a45_54=c(-.00038,.28),a55_65=c(-1.00,.57),p49=c(-1.29,.50),p80=c(.13,.35),p00=c(.32,.52)),opp=v(a12_24=c(-2.59,.52),a25_34=c(-.74,.35),a45_54=c(-.74,.54),a55_65=c(-2.04,.89),p49=c(-1.44,.88),p80=c(.56,.62),p00=c(1.09,.87)))
  for(s in names(smp)) {x <- g[smp[[s]]]; cu <- cbind(cubic(x),P(x),ctl(x)); ba <- cbind(bands(x),P(x),ctl(x)); cmp("S1",paste(s,"cubic"),ols(x,cu),A[[s]]); cmp("S1",paste(s,"bands"),ols(x,ba),B[[s]]); cmp("S2",paste(s,"cubic"),ols(x,cu,"lq"),A2[[s]]); cmp("S2",paste(s,"bands"),ols(x,ba,"lq"),B2[[s]])}
  E <- cbind(e1=g$e1,e2=g$e2); cmp("S3","1",ols(g,cbind(E,P(g),ctl(g))),v(e1=c(3.22,.19),e2=c(-1.09,.096),nmove=c(2.36,.087),depth=c(.56,.075)))
  cmp("S3","2",ols(g,cbind(cubic(g),E,P(g),ctl(g))),v(age=c(1.63,.18),age2=c(-.36,.046),age3=c(.024,.0040),e1=c(.36,.34),e2=c(.076,.14),nmove=c(2.34,.087),depth=c(.54,.075)))
  cmp("S4","1",ols(g,cbind(bands(g),E,P(g),ctl(g))),v(a12_24=c(-.29,.36),a25_34=c(.11,.23),a45_54=c(-.77,.29),a55_65=c(-1.65,.51),e1=c(3.04,.25),e2=c(-.90,.11),nmove=c(2.36,.087),depth=c(.55,.075)))
  half <- function(p) {q <- abs(p); .5*10^-ifelse(q>=.1,2,ifelse(q>=.01,3,ifelse(q>=.001,4,5)))*1.0001}   # published with two or three digits
  R <- rbindlist(res); R[,`:=`(same=abs(ours-published)<=half(published),same_se=abs(our_se-pub_se)<=half(pub_se))]
  cat("\n6. Published tables: coefficients and standard errors that are equal after rounding\n"); print(R[,.(coefficients=.N,equal=sum(same),se_equal=sum(same_se)),by=table])
  fwrite(R[,`:=`(ours=round(ours,5),our_se=round(our_se,5))],file.path(out,"pnas_strittmatter_tables.csv"))
})
