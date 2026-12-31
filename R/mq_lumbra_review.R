# Move quality 1995-2026 with every evaluated game: do Lumbra and TWIC agree, drift of the Elo scale, and age.
# Usage: Rscript R/mq_lumbra_review.R ROOT PART     PART = prep | sources | drift | drift_age | links | floor | gap | tail | equal | decline1..4 | own | nodes | sizes | trend1..2 | save
#         (prep first, save last; the others in any order, two at a time in 16 GB of memory)
# Reads  data/move_quality_lumbra/loss_{lumbra,twic}.csv.gz (R/mq_lumbra_loss.R). Prints, and writes its tables to data/move_quality_lumbra/results/;
#        save joins the ones used in docs/S4_move_quality.html, section 11, into intermediate/mq_early_*.csv
# Same models as R/mq_panel_drift.R and R/mq_panel_age.R, added up in pieces of 250,000 rows because the two sources
# together do not fit in memory at once. Standard errors allow for repeated games of a player and for the two players of a game.
suppressPackageStartupMessages({library(data.table);library(arrow)}); setDTthreads(4); options(width=190)
a <- commandArgs(TRUE); root <- a[1]; part <- a[2]; L <- file.path(root,"data/move_quality_lumbra"); P <- file.path(L,"review.parquet")
if(part=="prep") {
  keep <- c("game_id","order","year","date","source","white","id","link","elo","age","opp_id","opp_elo","opp_age","moves","loss","best","serious","loss_all","moves_late","loss_late","run","opp_loss")
  rd <- function(s) fread(file.path(L,paste0("loss_",s,".csv.gz")),select=keep,colClasses=list(character=c("game_id","id","opp_id","date")))[,tw:=as.numeric(s=="twic")]
  d <- rbind(rd("lumbra"),rd("twic")); cat("evaluated: games by source\n"); print(d[,.(games=uniqueN(game_id),both10=round(mean(moves>=10&!is.na(opp_loss)),4)),by=tw])
  print(dcast(unique(d[,.(game_id,tw,year)])[,.N,by=.(tw,year)],tw~year,value.var="N")); print(dcast(d[age%between%c(25,95),.N,by=.(tw,b=cut(age,c(25,40,50,60,70,96),right=FALSE))],tw~b,value.var="N"))
  cat("long error runs, %\n"); print(d[,.(r=round(100*mean(run>=6),2)),keyby=.(tw,year)][,paste(year,r,sep=":",collapse=" "),by=tw]$V1)
  d <- d[moves>=10&!is.na(opp_loss)&age%between%c(25,90)]; for(v in c("elo","opp_elo")) set(d,j=v,value=as.numeric(d[[v]]))
  new <- d$tw==1&d$date>="2024-03-01"; for(v in c("elo","opp_elo")) {i <- which(new&d[[v]]<2000); set(d,i=i,j=v,value=(d[[v]][i]-800)/0.6)}
  d[,g:=.GRP,by=game_id]; d[,p:=.GRP,by=id]; d[,opp_link:=link[match(paste(g,!white),paste(g,white))]]; d[,c("game_id","id","opp_id","date"):=NULL]; setorder(d,g); write_parquet(d,P); cat(nrow(d),"player-games",uniqueN(d$p),"players\n"); quit()
}
d <- as.data.table(read_parquet(P)); for(v in c("white","loss","loss_all","loss_late","opp_loss","moves_late")) set(d,j=v,value=as.numeric(d[[v]]))

# ---- least squares in pieces, with player effects if fe; covariance of the coefficients j, clustered by player and by game
pieces <- function(g,m=250000) {n <- length(g); e <- integer(); s <- 0; while(s<n) {t <- min(s+m,n); while(t<n&&g[t+1]==g[t]) t <- t+1; e <- c(e,t); s <- t}; Map(seq.int,c(0,head(e,-1))+1,e)}
ols <- function(d,Xf,y,jf,fe=FALSE,rows=FALSE) {
  z <- pieces(d$g); u <- unique(d$p); pi <- match(d$p,u); np <- length(u); C <- 0; M <- NULL
  addto <- function(M,x,i) {r <- rowsum(x,i,reorder=FALSE); if(is.null(M)) M <- matrix(0,np,ncol(x)); k <- as.integer(rownames(r)); M[k,] <- M[k,]+r; M}
  for(i in z) {X <- cbind(Xf(d[i]),.y=d[[y]][i]); C <- C+crossprod(X); if(fe) M <- addto(M,X,pi[i])}
  if(fe) {n <- tabulate(pi,np); C <- C-crossprod(M/sqrt(n)); M <- M/n}
  q <- ncol(C)-1; nm <- colnames(C)[1:q]; ok <- diag(C)[1:q]>1e-8; R <- qr(cov2cor(C[1:q,1:q][ok,ok]),tol=1e-9); k <- which(ok)[sort(R$pivot[seq_len(R$rank)])]
  B <- solve(C[k,k]); b <- B%*%C[k,q+1]; j <- match(jf,nm[k]); if(anyNA(j)) stop("coefficient dropped: ",paste(jf[is.na(j)],collapse=" ")); S <- NULL; V <- 0; W <- if(rows) matrix(0,nrow(d),length(j))
  for(i in z) {X <- Xf(d[i])[,k,drop=FALSE]; r <- d[[y]][i]; if(fe) {m <- M[pi[i],,drop=FALSE]; X <- X-m[,k]; r <- r-m[,q+1]}; w <- (X*as.vector(r-X%*%b))%*%B[,j,drop=FALSE]; if(rows) W[i,] <- w; S <- addto(S,w,pi[i]); V <- V+crossprod(rowsum(w,d$g[i],reorder=FALSE))-crossprod(w)}
  list(b=setNames(as.vector(b),nm[k]),V=V+crossprod(S),rows=W,n=nrow(d),games=uniqueN(d$g),players=np)
}
ages <- function(g) cbind(a25=pmin(g,40),a40=pmin(pmax(g-40,0),10),a50=pmin(pmax(g-50,0),10),a60=pmin(pmax(g-60,0),10),a70=pmax(g-70,0))
dum <- function(x,l,n) {m <- outer(x,l,"==")*1; colnames(m) <- paste0(n,l); m}
elos <- function(x) {e <- (x$elo-2200)/100; o <- (x$opp_elo-2200)/100; cbind(e=e,o=o,e2=e^2,o2=o^2)}
srcterm <- function(x) {e <- (x$elo-2200)/100; o <- (x$opp_elo-2200)/100; cbind(tw=x$tw,twe=x$tw*e,two=x$tw*o)}
for(e in parse("R/mq_panel_drift.R")) if(is.call(e)&&identical(e[[1]],as.name("<-"))&&as.character(e[[2]])[1]=="trend") eval(e)
# strength behind a fixed Elo by year; extra = function giving more columns
drift <- function(d,y="loss",extra=NULL,scale=NULL) {
  yr <- sort(unique(d$year)); f <- ols(d,function(x) cbind(one=1,elos(x),white=x$white,ages(x$age),if(!is.null(extra)) extra(x),dum(x$year,yr[-1],"y")),y,paste0("y",yr[-1]))
  k <- -(f$b[["e"]]+f$b[["o"]]+2*f$b[["e2"]]*mean((d$elo-2200)/100)+2*f$b[["o2"]]*mean((d$opp_elo-2200)/100))/100; if(!is.null(scale)) k <- scale
  j <- paste0("y",yr[-1]); list(year=yr,v=c(0,-f$b[j]/k),V=rbind(0,cbind(0,f$V/k^2)),scale=k,n=f$n,games=f$games,players=f$players,b=f$b)
}
sub <- function(f,y) {i <- f$year%in%y; H <- diag(length(f$year)); f$year <- f$year[i]; f$v <- f$v[i]; f$V <- f$V[i,i]; f}
line <- function(m,f) trend(m,f)[,.(measure,per_decade=round(drift_decade,1),se=round(pmax(se,se_years),1),low=round(drift_decade-1.96*pmax(se,se_years)),high=round(drift_decade+1.96*pmax(se,se_years)),elo100=round(elo100,3),games)]
three <- function(m,f) rbind(line(paste(m,"1995-2014"),f),line(paste(m,"1995-2004"),sub(f,1995:2004)),line(paste(m,"2005-2014"),sub(f,2005:2014)))
l <- d[tw==0]; RES <- file.path(L,"results"); dir.create(RES,FALSE); keep <- function(n,x) {fwrite(x,file.path(RES,paste0(n,".csv"))); print(x)}

if(part=="sources") {
  eb <- c(0,1800,2000,2200,2400,2600,3000)
  cat("1. Mean loss by Elo and period\n"); print(dcast(d[,.(loss=round(mean(loss),3)),by=.(per=paste0(fifelse(tw==1,"T","L"),cut(year,c(1994,1999,2004,2011,2014,2019,2026),labels=c("95-99","00-04","05-11","12-14","15-19","20-26"))),elo=cut(elo,eb,right=FALSE))],elo~per,value.var="loss"))
  cat("\n2. TWIC minus Lumbra, 2012-2014, at equal Elo, opponent, age, year and colour (Elo; positive = TWIC stronger)\n")
  c3 <- d[year%between%c(2012,2014)]; both <- intersect(c3[tw==1,unique(p)],c3[tw==0,unique(p)])
  k0 <- drift(c3)$scale
  dif <- function(m,x,y="loss",fe=FALSE) {f <- ols(x,function(x) cbind(if(!fe) cbind(one=rep(1,nrow(x))),tw=x$tw,elos(x),white=x$white,if(!fe) ages(x$age),dum(x$year,2013:2014,"y")),y,"tw",fe); s <- sqrt(f$V[1])/k0; data.table(m,elo=round(-f$b[["tw"]]/k0,1),se=round(s,1),low=round(-f$b[["tw"]]/k0-1.96*s),high=round(-f$b[["tw"]]/k0+1.96*s),n=f$n)}
  keep("sources",rbind(dif("all",c3),dif("opening moves included",c3,"loss_all"),dif("without long error runs",c3[run<6]),dif("Lumbra by FIDE ID only",c3[link=="id"&opp_link=="id"]),
    dif("Elo <1800",c3[elo<1800]),dif("Elo 1800-1999",c3[elo>=1800&elo<2000]),dif("Elo 2000-2199",c3[elo>=2000&elo<2200]),dif("Elo 2200-2399",c3[elo>=2200&elo<2400]),dif("Elo 2400-2599",c3[elo>=2400&elo<2600]),dif("Elo 2600+",c3[elo>=2600]),
    dif("both players 2200+",c3[elo>=2200&opp_elo>=2200]),dif("both players under 2200",c3[elo<2200&opp_elo<2200]),
    dif("age 25-39",c3[age<40]),dif("age 40-59",c3[age%between%c(40,59)]),dif("age 60+",c3[age>=60]),dif("players in both, not compared with themselves",c3[p%in%both]),dif("same player with himself (player effects)",c3[p%in%both],fe=TRUE),
    dif("2012",c3[year==2012]),dif("2013",c3[year==2013]),dif("2014",c3[year==2014])))
  cat("slope of loss on Elo by source: "); for(s in 0:1) cat(round(100*drift(c3[tw==s])$scale,3),""); cat("\nElo gap between sources in each age band, relative to 25-39 (does the age pattern differ?)\n")
  f <- ols(c3,function(x) {A <- cut(x$age,c(25,40,50,60,70,91),right=FALSE,labels=c("a25","a40","a50","a60","a70")); m <- dum(as.character(A),c("a40","a50","a60","a70"),""); t <- m*x$tw; colnames(t) <- paste0("t",colnames(m)); cbind(one=1,srcterm(x),elos(x),white=x$white,m,t,dum(x$year,2013:2014,"y"))},"loss",paste0("ta",c(40,50,60,70)))
  v <- -f$b[paste0("ta",c(40,50,60,70))]/k0; print(rbind(elo=round(v,1),se=round(sqrt(diag(f$V))/k0,1))); w <- sum(v*solve(f$V/k0^2,v)); cat("joint test p =",signif(pchisq(w,4,lower.tail=FALSE),2),"\n")
}
if(part=="drift") {
  fl <- drift(l); ft <- drift(d[tw==1]); f1 <- drift(d,extra=function(x) cbind(tw=x$tw)); fj <- drift(d,extra=srcterm)
  y <- merge(merge(data.table(year=fj$year,joint=round(fj$v),se=round(sqrt(diag(fj$V)),1)),data.table(year=fl$year,lumbra=round(fl$v)),all.x=TRUE),data.table(year=ft$year,twic=round(ft$v)),all.x=TRUE); cat("3. Strength behind a fixed Elo\n"); print(y)
  keep("years",data.table(year=fj$year,elo=fj$v,se=sqrt(diag(fj$V)),earlier=c(fl$v,rep(NA,length(fj$year)-length(fl$v))),twic=c(rep(NA,17),ft$v)))
  cat("\n4. Drift per decade\n"); keep("drift",rbind(three("Lumbra",fl),line("TWIC 2012-2026",ft),line("TWIC 2012-2019",sub(ft,2012:2019)),line("TWIC 2015-2026",sub(ft,2015:2026)),line("Joint 1995-2026, one source term",f1),line("Joint 1995-2026, source term by Elo",fj),line("Joint 1995-2004",sub(fj,1995:2004)),line("Joint 2005-2014",sub(fj,2005:2014)),line("Joint 2015-2026",sub(fj,2015:2026)),line("Joint 2005-2026",sub(fj,2005:2026))))
  t <- fj$year-2005; X <- cbind(1,t,pmax(t,0)); H <- solve(crossprod(X),t(X)); b <- H%*%fj$v; r <- fj$v-X%*%b; s <- pmax(sqrt(diag(H%*%fj$V%*%t(H))),sqrt(sum(r^2)/(length(t)-3)*diag(solve(crossprod(X))))); cat("\nBreak in 2005 (joint): before",round(10*b[2],1),"; change after 2005",round(10*b[3],1),"SE",round(10*s[3],1),"\n")
  cat("\nyears t-test of smooth acceleration, joint and Lumbra\n"); print(rbind(trend("joint",fj),trend("lumbra",fl))[,.(measure,change_in_drift=round(change_in_drift,1),se=round(pmax(change_se,change_se_years),1))])
}
if(part=="links") {
  cat("5. Who is identified by FIDE ID (tag) or by exact name, Lumbra: % by FIDE ID, and lowest Elos\n"); print(l[,.(n=.N,id=round(100*mean(link=="id"),1),p1=quantile(elo,.01),p5=quantile(elo,.05),mean=round(mean(elo)),under2000=round(100*mean(elo<2000),1),age=round(mean(age),1)),keyby=year])
  s <- l[,.(n=.N,id=round(100*mean(link=="id"),1),y1=min(year),y2=max(year)),by=source][order(-n)][1:10]; print(s); top <- s$source
  f <- drift(l); g <- function(m,x,...) three(m,drift(x,...))
  bsrc <- function(x) dum(x$source,top[-1],"s")
  keep("links",rbind(g("all",l),g("by ID",l[link=="id"]),g("by name",l[link!="id"]),g("both players by ID",l[link=="id"&opp_link=="id"]),g("all, source labels in the model",l,extra=bsrc),g("by ID, source labels",l[link=="id"],extra=bsrc),g("by name, source labels",l[link!="id"],extra=bsrc)))
  ii <- l[,.(a=any(link=="id"),b=any(link!="id")),by=p][a&b,p]; x <- l[p%in%ii]; cat("\nplayers seen both ways:",length(ii),"\n"); print(rbind(g("these, by ID",x[link=="id"]),g("these, by name",x[link!="id"])))
  cat("\nID minus name at equal Elo, opponent, age, year (Elo; positive = games by ID look stronger), by period\n")
  for(z in list(1995:1999,2000:2004,2005:2009,2010:2014)) {q <- l[year%in%z]; h <- function(q,ex=NULL,fe=FALSE) {r <- ols(q,function(x) cbind(if(!fe) cbind(one=rep(1,nrow(x))),id=(x$link=="id")*1,elos(x),white=x$white,if(!fe) ages(x$age),if(!is.null(ex)) ex(x),dum(x$year,sort(z)[-1],"y")),"loss","id",fe); sprintf("%.0f (%.0f)",-r$b[["id"]]/f$scale,sqrt(r$V[1])/f$scale)}
    cat(range(z),": all",h(q),"| with source labels",h(q,bsrc),"| same player",h(q,fe=TRUE),"\n")}
}
if(part=="floor") {
  g <- function(m,x,...) three(m,drift(x,...)); f <- drift(l)
  cat("6. Lowering of the minimum Elo: drift when only levels that were always rated are used\n")
  first <- l[,.(y0=min(year)),by=p]; old <- first[y0<=2000,p]
  keep("floor",rbind(g("all",l),g("both 2000+",l[elo>=2000&opp_elo>=2000]),g("both 2100+",l[elo>=2100&opp_elo>=2100]),g("both 2200+",l[elo>=2200&opp_elo>=2200]),g("both 2300+",l[elo>=2300&opp_elo>=2300]),
    g("Elo 2000-2199",l[elo>=2000&elo<2200]),g("Elo 2200-2399",l[elo>=2200&elo<2400]),g("Elo 2400-2599",l[elo>=2400&elo<2600]),
    g("already playing by 2000",l[p%in%old]),g("already by 2000, both 2200+",l[p%in%old&elo>=2200&opp_elo>=2200]),g("by ID, both 2200+",l[link=="id"&opp_link=="id"&elo>=2200&opp_elo>=2200]),
    g("Elo in steps of 100",l,scale=f$scale,extra=function(x) {k <- pmin(pmax(floor(x$elo/100),14),27); m <- pmin(pmax(floor(x$opp_elo/100),14),27); cbind(dum(k,c(14:21,23:27),"k"),dum(m,c(14:21,23:27),"m"))}),
    g("without long error runs",l[run<6]),g("opening moves included",l,y="loss_all"),g("moves 31-100",l[moves_late>=10],y="loss_late"),
    g("aged 25-39",l[age<40],scale=f$scale),g("aged 40-59",l[age%between%c(40,59)],scale=f$scale),g("aged 60+",l[age>=60],scale=f$scale)))
  j <- drift(d[elo>=2200&opp_elo>=2200],extra=srcterm); cat("\nJoint, both players 2200+\n"); keep("floor2200",rbind(line("1995-2026",j),line("1995-2004",sub(j,1995:2004)),line("2005-2014",sub(j,2005:2014)),line("2015-2026",sub(j,2015:2026)),line("2005-2026",sub(j,2005:2026))))
}
bn <- c("a40","a50","a60","a70")
if(part=="equal") {
  eq <- function(m,x,opp=TRUE) {yr <- sort(unique(x$year)); u <- uniqueN(x$tw)>1; f <- ols(x,function(x) {A <- as.character(cut(x$age,c(25,40,50,60,70,91),right=FALSE,labels=c("a25",bn))); cbind(one=1,elos(x),white=x$white,if(opp) cbind(ol=x$opp_loss),if(u) srcterm(x),dum(A,bn,""),dum(x$year,yr[-1],"y"))},"loss",bn)
    k <- -(f$b[["e"]]+2*f$b[["e2"]]*mean((x$elo-2200)/100))/100; data.table(games=m,band=c("40-49","50-59","60-69","70+"),elo=-f$b[bn]/k,se=sqrt(diag(f$V))/k,player_games=f$n)}
  cat("7. Play against that of 25-39 with the SAME Elo (Elo; negative = worse)\n")
  keep("equal",rbind(eq("Earlier games 1995-2004",l[year<=2004]),eq("Earlier games 2005-2014",l[year>=2005]),eq("Earlier games 2012-2014",l[year>=2012]),eq("TWIC 2012-2014",d[tw==1&year<=2014]),eq("TWIC 2015-2026",d[tw==1&year>2014]),eq("Both",d),eq("Both, players 2200+",d[elo>=2200&opp_elo>=2200])))
}
if(startsWith(part,"decline")) {
  bd <- paste0("a",c(40,50,60,70)); ab <- function(g) ages(g)[,-1]
  two <- function(W,x) {q <- 0; for(i in pieces(x$g)) q <- q+crossprod(rowsum(W[i,],x$g[i],reorder=FALSE)); q+crossprod(rowsum(W,x$p))-crossprod(W)}
  eng <- function(m,x) {yr <- sort(unique(x$year)); u <- uniqueN(x$tw)>1; Lc <- rbind(diag(4),c(-1,0,1,0))
    c0 <- ols(x,function(x) cbind(one=1,elo=x$elo,oe=x$opp_elo,ol=x$opp_loss,if(u) srcterm(x),ab(x$age),dum(x$year,yr[-1],"y")),"loss","elo"); k <- -c0$b[["elo"]]
    f <- ols(x,function(x) cbind(ab(x$age),oe=x$opp_elo/100,ol=x$opp_loss,if(u) cbind(tw=x$tw),dum(x$year,yr[-1],"y")),"loss",bd,TRUE,TRUE); r <- ols(x,function(x) cbind(ab(x$age),dum(x$year,yr[-1],"y")),"elo",bd,TRUE,TRUE)
    o <- function(w,b,V) data.table(games=m,measure=w,band=c("40s","50s","60s","70+","60s minus 40s"),decline=as.vector(Lc%*%b),se=sqrt(diag(Lc%*%V%*%t(Lc))),player_games=f$n,players=f$players,n_games=f$games,loss100=100*k)
    rbind(o("Engine",-f$b[bd]/k,f$V/k^2),o("Rating",r$b[bd],r$V),o("Engine minus rating",-f$b[bd]/k-r$b[bd],two(-f$rows/k-r$rows,x)))}
  z <- switch(part,decline1=list(eng("Earlier games, 1995-2014",l),eng("Earlier games, by FIDE ID",l[link=="id"])),decline2=list(eng("Earlier games, 1995-2004",l[year<=2004]),eng("Earlier games, 2005-2014",l[year>=2005]),eng("Earlier games, 1995-2011",l[year<=2011])),
    decline3=list(eng("TWIC, 2012-2026",d[tw==1])),decline4=list(eng("Both, 1995-2026",d))); keep(part,rbindlist(z))
}
if(part=="drift_age") {
  k <- drift(d,extra=srcterm)$scale; G <- list(`25-39`=c(25,39),`40-49`=c(40,49),`50-59`=c(50,59),`60-69`=c(60,69),`70+`=c(70,90),Everyone=c(25,90))
  keep("drift_age",rbindlist(lapply(names(G),function(a) {f <- drift(d[age%between%G[[a]]],extra=srcterm,scale=k); w <- function(n,y) {t <- trend(n,sub(f,y)); data.table(age=a,years=n,per_decade=t$drift_decade,se=pmax(t$se,t$se_years),change=-t$change_in_drift,change_se=pmax(t$change_se,t$change_se_years))}
    rbind(w("1995-2026",1995:2026),w("1995-2004",1995:2004),w("2005-2026",2005:2026),w("2005-2026 without 2020 and 2021",setdiff(2005:2026,2020:2021)),w("2005-2023",2005:2023))})))
}
if(part=="own") {   # the same player from one year to the next, no reference group: section 8.4 of S4 with the drift of each year
  yv <- fread(file.path(RES,"years.csv")); dr <- fread(file.path(RES,"drift.csv")); full <- function(g) {x <- ages(g); x[,1] <- x[,1]-40; x}; bf <- paste0("a",c(25,40,50,60,70)); d[,adj:=yv$elo[match(year,yv$year)]-yv$elo[yv$year==2012]]
  one <- function(m,x,sd) {u <- uniqueN(x$tw)>1; X <- function(e) function(x) cbind(full(x$age),oe=(x$opp_elo+x$adj+e*(x$year-2012))/100,if(u) cbind(tw=x$tw)); yr <- sort(unique(x$year))
    k <- -ols(x,function(x) cbind(one=1,elo=x$elo,oe=x$opp_elo,ol=x$opp_loss,if(u) srcterm(x),ages(x$age)[,-1],dum(x$year,yr[-1],"y")),"loss","elo")$b[["elo"]]
    f <- ols(x,X(0),"loss",bf,TRUE); g <- ols(x,X(1),"loss",bf,TRUE); by <- -(g$b[bf]-f$b[bf])/k; r <- ols(x,function(x) cbind(full(x$age)),"elo",bf,TRUE)
    rbind(data.table(games=m,measure="Quality of the moves",band=c("25-39","40s","50s","60s","70+"),change=-f$b[bf]/k,se=sqrt(diag(f$V)/k^2+(by*sd)^2)),data.table(games=m,measure="Rating",band=c("25-39","40s","50s","60s","70+"),change=r$b[bf],se=sqrt(diag(r$V))))}
  s <- function(n) dr[measure==n,se]/10
  keep("own",rbind(one("1995-2004",d[year<=2004],s("Joint 1995-2004")),one("2005-2014",d[year%between%c(2005,2014)],s("Joint 2005-2014")),one("TWIC 2012-2026",d[tw==1],s("TWIC 2012-2026"))))
}
if(part=="nodes") {   # drift with 25,000 instead of 1,000 nodes, on the TWIC games scored with both
  D <- file.path(root,"data/move_quality_panel"); rm(d,l); s <- rbindlist(lapply(c("sample.csv.gz","extension.csv.gz"),function(x) fread(file.path(D,x),select=c("game_id","date")))); new <- s[date>=as.IDate("2024-03-01"),game_id]
  rd <- function(x) fread(file.path(D,paste0("loss_",x,".csv.gz")),select=c("game_id","white","id","year","elo","opp_elo","age","moves","loss","opp_loss"))[moves>=10&!is.na(opp_loss)&age%between%c(25,90)]
  h <- rd("25000"); o <- rd("1000_back")[game_id%in%h$game_id]; k <- merge(o[,.(game_id,white)],h[,.(game_id,white)],by=c("game_id","white")); x <- rbind(o[k,on=c("game_id","white")][,hi:=0],h[k,on=c("game_id","white")][,hi:=1])
  for(v in c("elo","opp_elo")) {set(x,j=v,value=as.numeric(x[[v]])); x[game_id%in%new&get(v)<2000,(v):=(get(v)-800)/0.6]}; x[,`:=`(g=.GRP,white=white*1),by=game_id]; x[,p:=.GRP,by=id]; setorder(x,g); yr <- sort(unique(x$year)); y1 <- paste0("y",yr[-1])
  f <- ols(x,function(x) {X <- cbind(one=1,elos(x),white=x$white,ages(x$age),dum(x$year,yr[-1],"y")); A <- X*(1-x$hi); B <- X*x$hi; colnames(B) <- paste0("h",colnames(X)); cbind(A,B)},"loss",c(y1,paste0("h",y1)),rows=TRUE); f$V <- crossprod(rowsum(f$rows,x$p))+crossprod(rowsum(f$rows,x$g))-crossprod(rowsum(f$rows,2*x$g+x$white))   # the two budgets of a player-game are one cluster
  sl <- function(p) -(f$b[[paste0(p,"e")]]+f$b[[paste0(p,"o")]]+2*f$b[[paste0(p,"e2")]]*mean((x$elo-2200)/100)+2*f$b[[paste0(p,"o2")]]*mean((x$opp_elo-2200)/100))/100; k0 <- sl(""); k1 <- sl("h"); n <- length(y1)
  M <- cbind(diag(n)/k0,-diag(n)/k1); v <- as.vector(M%*%f$b[c(y1,paste0("h",y1))]); V <- M%*%f$V%*%t(M); fd <- list(year=yr,v=c(0,v),V=rbind(0,cbind(0,V)),scale=k0,n=nrow(x)/2,games=uniqueN(x$g),players=uniqueN(x$p))
  lo <- fd; lo$v <- c(0,-f$b[y1]/k0); lo$V <- rbind(0,cbind(0,f$V[1:n,1:n]/k0^2)); hi <- fd; hi$v <- c(0,-f$b[paste0("h",y1)]/k1); hi$V <- rbind(0,cbind(0,f$V[n+1:n,n+1:n]/k1^2)); print(rbind(trend("1,000",lo),trend("25,000",hi),trend("difference",fd))); keep("nodes",rbind(line("1,000 nodes",lo),line("25,000 nodes",hi),line("25,000 minus 1,000",fd)))
}
if(part=="sizes") {
  A <- function(x,n) x[,.(games=n,player_games=.N,players=uniqueN(p),elo=mean(elo),loss=mean(loss)),keyby=.(band=cut(age,c(25,40,50,60,70,91),right=FALSE,labels=c("25-39","40-49","50-59","60-69","70+")))]
  keep("sizes",rbind(A(l,"earlier"),A(d[tw==1],"twic"),A(d,"both"))); print(d[,.(games=uniqueN(g),player_games=.N,players=uniqueN(p)),by=tw]); print(d[,.(games=uniqueN(g),players=uniqueN(p),player_games=.N)])
  y <- unique(d[,.(p,year,age)])[,.(y0=min(year),y1=max(year),a0=min(age),a1=max(age)),by=p]; cat("players seen by 45 and again at 65+ in evaluated games:",y[a0<=45&a1>=65,.N],"; with 15+ years between first and last game:",y[y1-y0>=15,.N],"\n")
}
if(startsWith(part,"trend")) {   # is the yearly drift changing over 2005-2026, the years of the rating lists? (sign of ratings: negative = they fall behind faster)
  y0 <- 2005:2026; w <- function(m,f) {t <- trend(m,sub(f,y0)); data.table(check=m,change=-t$change_in_drift,se=pmax(t$change_se,t$change_se_years),per_decade=t$drift_decade,se_drift=pmax(t$se,t$se_years))}
  ageterm <- function(x) {t <- cbind(srcterm(x),ages(x$age)*x$tw); colnames(t)[4:8] <- paste0("t",colnames(t)[4:8]); t}
  if(part=="trend1") {f <- drift(d,extra=srcterm); r <- rbind(w("Main",f),w("One source term, the same at every Elo",drift(d,extra=function(x) cbind(tw=x$tw))),w("Source term by Elo and age",drift(d,extra=ageterm)),w("Without probable transcription errors",drift(d[run<6],extra=srcterm)),w("Earlier games to 2014, TWIC from 2012, only games by FIDE ID",drift(d[link=="id"&opp_link=="id"],extra=srcterm)))
    h <- f; h$v <- h$v+10*(h$year>=2015); cat("effect of placing TWIC 10 Elo higher:",w("",h)$change-w("",f)$change,"\n")}
  if(part=="trend2") r <- rbind(w("Both players 2200 or more",drift(d[elo>=2200&opp_elo>=2200],extra=srcterm)),w("Elo under 2200",drift(d[elo<2200],extra=srcterm)),w("Elo 2200 or more",drift(d[elo>=2200],extra=srcterm)),w("Both players aged 25-39",drift(d[age<40&opp_age%between%c(25,39)],extra=srcterm)),w("Moves 31-100 only",drift(d[moves_late>=10],"loss_late",extra=srcterm)),w("Share of serious errors",drift(d[,err:=100*serious],"err",extra=srcterm)))
  keep(part,r)
}
if(part=="save") {
  r <- function(n) fread(file.path(RES,paste0(n,".csv"))); w <- function(n,x,k=4) {i <- names(x)[sapply(x,is.double)]; fwrite(copy(x)[,(i):=lapply(.SD,round,k),.SDcols=i],paste0("intermediate/mq_early_",n,".csv")); x}
  a <- rbindlist(lapply(paste0("decline",1:4),r)); g <- fread("intermediate/mq_age_decline.csv")[measure=="Games at both budgets: 25,000 minus 1,000",.(band,gap=decline,gse=se)]   # correction of S4, section 6.4: from TWIC games, added to every row as if independent
  e <- merge(a[measure!="Rating"],g,by="band",sort=FALSE)[,`:=`(measure=paste(base::sub("Engine","Engine corrected to 25,000 nodes",measure)),decline=decline+gap,se=sqrt(se^2+gse^2))][,c("gap","gse"):=NULL]
  a <- rbind(a,e)[,`:=`(low=decline-1.96*se,high=decline+1.96*se)]; print(dcast(w("decline",a)[,.(games,measure,band=factor(band,unique(a$band)),v=sprintf("%.1f [%.1f, %.1f]",decline,low,high))],games+measure~band,value.var="v"))
  w("drift_years",r("years"),2); w("drift",rbind(r("drift"),r("floor")[!grepl("^all ",measure)],r("floor2200")[,measure:=paste("Joint, both 2200+",measure)],r("links")[!grepl("^all 1|^all 2",measure)],r("tail")[!grepl("^main",measure)],r("nodes")[,measure:=paste("37,002 TWIC games,",measure)]))
  w("trend",rbind(r("trend1"),r("trend2")));
  # S2, section 3.4: change of the decline at 70 per decade of birth under drift0, minus the trend of the drift measured by the moves (errors of both, as independent)
  k <- rbindlist(lapply(c(none="",`rating and entry`="_lag_entry"),function(x) fread(file.path(root,"data",paste0("decline40_effects",x,".csv")))[group=="Pooled"&model=="base"&quantity=="cohort_slope"&variant=="drift0"&age==70,.(k70=value,kse=(hi-lo)/3.92)]),idcol="controls")
  t <- rbind(rbind(r("trend1"),r("trend2"))[,.(trend=check,change,se)],r("drift_age")[years%in%c("2005-2026 without 2020 and 2021","2005-2026")&age%in%c("Everyone","70+")&!(age=="Everyone"&years=="2005-2026"),.(trend=paste(age,years),change,se=change_se)])
  w("cohort",k[,.(trend=t$trend,cohort70=k70-t$change,se=sqrt(kse^2+t$se^2)),by=controls][,`:=`(low=cohort70-1.96*se,high=cohort70+1.96*se)]); for(n in c("sources","equal","drift_age","own","sizes")) w(n,r(n))
}
if(part=="gap") {
  g <- function(x) {f <- drift(x); f}; fi <- drift(l[link=="id"]); fn <- drift(l[link!="id"]); k <- drift(l)$scale
  z <- rbindlist(lapply(1995:2014,function(yy) {q <- l[year==yy]; h <- function(q,fe=FALSE) {r <- ols(q,function(x) cbind(if(!fe) cbind(one=rep(1,nrow(x))),id=(x$link=="id")*1,elos(x),white=x$white,if(!fe) ages(x$age)),"loss","id",fe); c(-r$b[["id"]]/k,sqrt(r$V[1])/k)}
    a <- h(q); b <- h(q[run<6]); s <- h(q,TRUE); data.table(year=yy,id_minus_name=round(a[1]),se=round(a[2]),no_long_runs=round(b[1]),same_player=round(s[1]),se_same=round(s[2]),run6_id=round(100*q[link=="id",mean(run>=6)],2),run6_name=round(100*q[link!="id",mean(run>=6)],2))}))
  z[,`:=`(drift_id=round(fi$v),drift_name=round(fn$v))]; cat("9. Games by FIDE ID tag minus games by name, at equal Elo, opponent and age (Elo), and the drift of each from 1995\n"); print(z)
  cat("\nID tag by source and period, % of player-games\n"); print(dcast(l[,.(v=round(100*mean(link=="id"))),by=.(source,per=cut(year,c(1994,2000,2004,2009,2014),labels=c("95-00","01-04","05-09","10-14")))],source~per,value.var="v"))
  for(w in list(1995:2000,2001:2014)) for(m in c("id","name")) print(line(paste(m,min(w),max(w)),drift(l[year%in%w&(link=="id")==(m=="id")],scale=k)))
}
if(part=="tail") {
  # Early years have more games with a wrong move or a wrong player: does the slow drift before 2005 depend on that tail?
  l[,`:=`(cap=pmin(loss,6),miss=-100*best,err=100*serious)]
  keep("tail",rbind(three("main",drift(l)),three("loss per game limited to 6",drift(l,"cap")),three("games where neither side loses over 5",drift(l[loss<5&opp_loss<5])),three("share of best moves",drift(l,"miss")),three("share of serious errors",drift(l,"err"))))
}
