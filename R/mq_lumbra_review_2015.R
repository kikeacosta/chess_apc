# Move quality 1995-2026 with the Lumbra games of 2015-2025 added: the analyses fixed beforehand in intermediate/mq_lumbra_2015_rules.md
# Usage: Rscript R/mq_lumbra_review_2015.R ROOT PART [A|B]     PART = prep | gap | main | age1 | age2 | chk1 | chk2 | chk3 | chk4 | save,
#        and, for S4 section 11 but not in the rules: size | level | gapsep | slope1..3 | equal | dec1 | dec2 | dec3 | dec4 | ... | dec9 | period1 | period2 | own | save2 (B)
#        (prep first, then gap and main, which decide between versions A and B; then the others with that version; two at a time in 16 GB)
# Version A: one gap between the sources by Elo, the same in every year (the model of R/mq_lumbra_review.R). Version B: the gap is free in
# every year 2012-2025; the games of 2026, only in TWIC, take the gap of 2025.
# Reads  data/move_quality_lumbra_2015/loss_{lumbra,lumbra15,twic}.csv.gz (R/mq_lumbra_loss.R). Writes its tables to results/ in that folder;
#        save joins them into intermediate/mq_2015_*.csv. The files of 1995-2014 (move_quality_lumbra, mq_early_*) are not touched.
suppressPackageStartupMessages({library(data.table);library(arrow)}); setDTthreads(4); options(width=190)
a <- commandArgs(TRUE); root <- a[1]; part <- a[2]; ver <- if(length(a)>2) a[3] else "A"; L <- file.path(root,"data/move_quality_lumbra_2015"); P <- file.path(L,"review.parquet")
# games not played over the board, by the text of the event and the site: correspondence (engines allowed), online and hybrid. Not listed: sites that
# only show the games (faroechess.com, followchess.com) and over-the-board events with a sponsor's name (chess.com IoM Masters, CCA/ICC Open)
remote <- function(event,site) {e <- tolower(event); s <- tolower(site); corr <- "iccf|corresp|\\bcorr\\b|fernschach|remoteschach|ficgs|schemingmind|e-?mail"
  grepl(paste0(corr,"|^lss\\b"),s)|grepl(paste0(corr,"|postal"),e)|grepl("play\\.chessbase|playchess|chess\\.com|chess24|lichess|tornelo|on-?line|internet|^icc$|asianchess\\.com",s)|
    grepl("\\bdsol\\b|verkossa|h[yi\u00ed]brid|on-?line|en l[i\u00ed]nea|\\bvirtual\\b",e)&!grepl("Hastings Hybrid",event,fixed=TRUE)}
if(part=="prep") {
  keep <- c("game_id","year","date","source","white","id","link","elo","age","opp_id","opp_elo","opp_age","moves","loss","serious","moves_late","loss_late","run","opp_loss")
  rd <- function(s) fread(file.path(L,paste0("loss_",s,".csv.gz")),select=keep,colClasses=list(character=c("game_id","id","opp_id","date")))[,both10:=moves>=10&!is.na(opp_loss)][,`:=`(tw=as.numeric(s=="twic"),new=s=="lumbra15")]
  d <- rbind(rd("lumbra"),rd("lumbra15"),rd("twic")); cat("evaluated: games by source\n"); print(d[,.(games=uniqueN(game_id),both10=round(mean(both10),4),long_runs=round(100*mean(run>=6),2)),by=.(tw,new)])
  sm <- function(f) fread(file.path(root,"data",f),select=c("game_id","event","site"),colClasses=list(character="game_id"),encoding="UTF-8")[remote(event,site),game_id]
  out <- list(old=sm("move_quality_lumbra/sample.csv.gz"),new=sm("move_quality_lumbra_2015/sample.csv.gz"),twic=c(sm("move_quality_panel/sample.csv.gz"),sm("move_quality_panel/extension.csv.gz"))); cat("not over the board, left out: "); print(lengths(out))
  d <- d[!game_id%in%unlist(out)]; print(d[,.(games=uniqueN(game_id)),by=.(tw,new)]); d <- d[both10&age%between%c(25,90)][,both10:=NULL]; for(v in c("elo","opp_elo")) set(d,j=v,value=as.numeric(d[[v]]))
  d[,late:=gsub(".","-",date,fixed=TRUE)>="2024-03-01"]; cat("Lumbra games of 2024 without month:",d[tw==0&year==2024&grepl("2024.??",date,fixed=TRUE),uniqueN(game_id)],"\n")
  for(v in c("elo","opp_elo")) {i <- which(d$late&d[[v]]<2000); set(d,i=i,j=v,value=(d[[v]][i]-800)/0.6)}     # FIDE's raise of March 2024 undone, both sources
  d[,g:=.GRP,by=game_id]; d[,p:=.GRP,by=id]; o <- d[,.(g,white=!white,opp_link=link)]; d[o,opp_link:=i.opp_link,on=.(g,white)]; rm(o)
  d[,c("game_id","id","opp_id","date"):=NULL]; setorder(d,g); write_parquet(d,P); cat(nrow(d),"player-games",uniqueN(d$g),"games",uniqueN(d$p),"players\n")
  print(dcast(d[,.N,by=.(tw,new,b=cut(age,c(25,40,50,60,70,96),right=FALSE))],tw+new~b,value.var="N")); print(dcast(d[,.(e=round(mean(elo))),by=.(tw,year)],tw~year,value.var="e")); quit()
}
want <- c("pieces","ols","ages","dum","elos","srcterm","drift","sub","trend"); for(f in c("R/mq_panel_drift.R","R/mq_lumbra_review.R")) for(e in parse(f)) if(is.call(e)&&identical(e[[1]],as.name("<-"))&&is.name(e[[2]])&&as.character(e[[2]])%in%want) eval(e)
RES <- file.path(L,"results"); dir.create(RES,FALSE); keep <- function(n,x) {fwrite(x,file.path(RES,paste0(n,".csv"))); print(x)}
if(part!="save") {
  cols <- c("g","p","year","source","white","link","opp_link","elo","age","opp_elo","opp_age","loss","opp_loss","run","tw","new","late",if(part%in%c("chk3","period2")) c("serious","moves_late","loss_late"))
  d <- as.data.table(read_parquet(P,col_select=all_of(cols))); for(v in intersect(c("white","loss","opp_loss","loss_late","moves_late"),cols)) set(d,j=v,value=as.numeric(d[[v]]))
}
free <- function(x) dum(pmin(x$year,2025),2012:2025,"g")*x$tw                                    # gap of each year, TWIC minus Lumbra
termA <- srcterm; termB <- function(x) cbind(free(x),srcterm(x)[,-1]); gapterm <- if(ver=="A") termA else termB; gap0 <- if(ver=="A") function(x) cbind(tw=x$tw) else free
# yearly change of the drift (sign of ratings: negative = they fall behind faster), with the larger of the two standard errors
w <- function(m,f,y=2005:2026) {t <- trend(m,sub(f,y)); data.table(check=m,change=-t$change_in_drift,se=pmax(t$change_se,t$change_se_years),se_sample=t$change_se,per_decade=t$drift_decade,se_drift=pmax(t$se,t$se_years),player_games=f$n)}
y2 <- setdiff(2005:2026,2020:2021)

if(part=="gap") {   # analysis 1
  x <- d[year%between%c(2012,2025)]; k <- drift(x,extra=function(x) cbind(tw=x$tw))$scale; yr <- 2012:2025; j <- paste0("g",yr)
  one <- function(m,x,extra=NULL,fe=FALSE,y=yr) {f <- ols(x,function(x) cbind(if(!fe) cbind(one=rep(1,nrow(x))),free(x),elos(x),white=x$white,if(!fe) ages(x$age),if(!is.null(extra)) extra(x),dum(x$year,yr[-1],"y")),"loss",j,fe)
    g <- list(year=yr,v=-f$b[j]/k,V=f$V/k^2,scale=k,n=f$n,games=f$games,players=f$players); t <- trend(m,sub(g,y)); s <- max(t$se,t$se_years)
    list(data.table(model=m,year=yr,gap=g$v,se=sqrt(diag(g$V))),data.table(model=m,mean_gap=mean(g$v),change_per_decade=t$drift_decade,se_sample=t$se,se_years=t$se_years,p=2*pt(-abs(t$drift_decade)/s,length(y)-2),n=f$n))}
  z <- list(one("equal Elo, opponent, age, colour",x),one("also a gap by Elo",x,function(x) srcterm(x)[,-1]),one("without 2020 and 2021",x,y=setdiff(yr,2020:2021)))
  both <- intersect(x[tw==1,unique(p)],x[tw==0,unique(p)]); z <- c(z,list(one("same player with himself",x[p%in%both],fe=TRUE)))
  keep("gap_years",rbindlist(lapply(z,`[[`,1))); print(dcast(rbindlist(lapply(z,`[[`,1))[,.(model,year,v=sprintf("%.0f (%.0f)",gap,se))],year~model,value.var="v")); keep("gap_change",rbindlist(lapply(z,`[[`,2)))
}
if(part=="main") {  # analyses 2 and 3
  A <- drift(d,extra=termA); B <- drift(d,extra=termB); l <- drift(d[tw==0]); t <- drift(d[tw==1]); o <- drift(d[new==FALSE],extra=termA); e <- function(f) c(f$v,rep(NA,32-length(f$v)))
  keep("years",data.table(year=1995:2026,A=A$v,A_se=sqrt(diag(A$V)),B=B$v,B_se=sqrt(diag(B$V)),lumbra=e(l),twic=c(rep(NA,17),t$v)))
  keep("main",rbind(w("Version A, 2005-2026",A),w("Version B, 2005-2026",B),w("Version B, 2005-2025",B,2005:2025),w("Version A, 2005-2025",A,2005:2025),w("Lumbra alone, 2005-2025",l,2005:2025),w("Lumbra alone, without 2020 and 2021",l,setdiff(2005:2025,2020:2021)),w("TWIC alone, 2012-2026",t,2012:2026),w("Without the new games, version A",o)))
}
if(part%in%c("age1","age2")) {  # analysis 5
  k <- drift(d,extra=gapterm)$scale; G <- list(age1=list(`70+`=c(70,90),`40-49`=c(40,49),`60-69`=c(60,69)),age2=list(`25-39`=c(25,39),`50-59`=c(50,59)))[[part]]
  keep(paste0(part,ver),rbindlist(lapply(names(G),function(a) {f <- drift(d[age%between%G[[a]]],extra=gapterm,scale=k); l <- drift(d[tw==0&age%between%G[[a]]],scale=k); rbind(w(paste0(a),f),w(paste0(a,", without 2020 and 2021"),f,y2),w(paste0(a,", Lumbra alone"),l,2005:2025))})))
}
g <- function(m,x,y="loss",e=gapterm,yr=2005:2026) w(m,drift(x,y,extra=e),yr)
if(part=="chk1") {ageterm <- function(x) {A <- ages(x$age)*x$tw; colnames(A) <- paste0("t",colnames(A)); cbind(gapterm(x),A)}
  keep(paste0(part,ver),rbind(g("Main",d),g("One source term, the same at every Elo",d,e=gap0),g("Source term by Elo and age",d,e=ageterm)))}
if(part=="chk2") keep(paste0(part,ver),rbind(g("Without probable transcription errors",d[run<6]),g("Only games by FIDE ID",d[link=="id"&opp_link=="id"]),g("Both players 2200 or more",d[elo>=2200&opp_elo>=2200]),g("Elo under 2200",d[elo<2200]),g("Elo 2200 or more",d[elo>=2200]),g("Both players aged 25-39",d[age<40&opp_age%between%c(25,39)])))
if(part=="chk3") {top <- d[tw==0,.N,by=source][order(-N)][N>=2000,source]; cat("origins with their own label:",length(top),"\n"); lab <- function(x) cbind(gapterm(x),dum(x$source,top[-1],"s"))
  keep(paste0(part,ver),rbind(g("Moves 31-100 only",d[moves_late>=10],"loss_late"),g("Share of serious errors",d[,err:=100*serious],"err"),g("A label for each origin within Lumbra",d,e=lab),w("Lumbra alone, a label for each origin",drift(d[tw==0],extra=function(x) dum(x$source,top[-1],"s")),2005:2025)))}
if(part=="chk4") {f <- drift(d,extra=gapterm); keep(paste0(part,ver),rbind(w("Without 2020 and 2021",f,y2),g("Elo under 2000",d[elo<2000]),g("Without games from March 2024",d[late==FALSE],yr=2005:2024)))}
# ---- parts added after the rules, to bring the rest of S4, section 11 up to date
bd <- paste0("a",c(40,50,60,70)); ab <- function(g) ages(g)[,-1]; l <- if(!startsWith(part,"save")) d[tw==0]; sets <- list(dec1=c("Lumbra, 1995-2014",1995,2014,0),dec2=c("Lumbra, 2015-2025",2015,2025,0),dec3=c("TWIC, 2012-2026",2012,2026,1),dec4=c("Both, 1995-2026",1995,2026,NA),dec5=c("Lumbra, 1995-2025",1995,2025,0),
  dec6=c("Lumbra, 1995-2004",1995,2004,0),dec7=c("Lumbra, 2005-2014",2005,2014,0),dec8=c("Lumbra, 1995-2011",1995,2011,0),dec9=c("Lumbra, 1995-2025, found by FIDE ID",1995,2025,0))
if(part=="size") {
  A <- function(x,n) x[,.(games=n,player_games=.N,players=uniqueN(p),elo=mean(elo),loss=mean(loss)),keyby=.(band=cut(age,c(25,40,50,60,70,91),right=FALSE,labels=c("25-39","40-49","50-59","60-69","70+")))]
  keep("size",rbind(A(l[new==FALSE],"Lumbra, 1995-2014"),A(l[new==TRUE],"Lumbra, 2015-2025"),A(l,"Lumbra, 1995-2025"),A(d,"both")))
  tot <- function(n,x) x[,.(games=n,n=uniqueN(g),player_games=.N,players=uniqueN(p))]; keep("totals",rbind(tot("Lumbra, 1995-2014",l[new==FALSE]),tot("Lumbra, 2015-2025",l[new==TRUE]),tot("Lumbra, 1995-2025",l),tot("both",d)))
  print(l[,.(id=round(100*mean(link=="id"),1),runs=round(100*mean(run>=6),2)),keyby=year])
}
if(part=="level") {   # gap at equal Elo by level and by age, all the shared years, and in 2020-2021 by origin
  x <- d[year%between%c(2012,2025)]; k <- drift(x,extra=function(x) cbind(tw=x$tw))$scale
  h <- function(m,x) {yr <- sort(unique(x$year)); f <- ols(x,function(x) cbind(one=1,tw=x$tw,elos(x),white=x$white,ages(x$age),dum(x$year,yr[-1],"y")),"loss","tw"); data.table(m,gap=-f$b[["tw"]]/k,se=sqrt(f$V[1])/k,n=f$n)}
  bn <- list(`<2000`=c(0,2000),`2000-2199`=c(2000,2200),`2200-2399`=c(2200,2400),`2400-2599`=c(2400,2600),`2600+`=c(2600,4000)); keep("level",rbind(h("all",x),rbindlist(lapply(names(bn),function(n) h(n,x[elo>=bn[[n]][1]&elo<bn[[n]][2]]))),h("25-39",x[age<40]),h("40-69",x[age%between%c(40,69)]),h("70+",x[age>=70]),
    h("2020-2021",x[year%in%2020:2021]),h("2020-2021, Legacy only",x[year%in%2020:2021&(tw==1|source=="Legacy Software Dump")]),h("2020-2021, Independent only",x[year%in%2020:2021&(tw==1|source=="Independent Collection")]),h("2020-2021, players in both",x[year%in%2020:2021][p%in%intersect(x[year%in%2020:2021&tw==1,p],x[year%in%2020:2021&tw==0,p])])))
}
if(part=="gapsep") {   # the gap of each year fitted on that year alone, so the effect of Elo may also change from year to year
  x <- d[year%between%c(2012,2025)]; k <- drift(x,extra=function(x) cbind(tw=x$tw))$scale; yr <- 2012:2025
  z <- rbindlist(lapply(yr,function(y) {f <- ols(x[year==y],function(x) cbind(one=rep(1,nrow(x)),tw=x$tw,elos(x),white=x$white,ages(x$age)),"loss","tw"); data.table(model="each year on its own",year=y,gap=-f$b[["tw"]]/k,se=sqrt(f$V[1])/k)}))
  m <- summary(lm(gap~I((year-2018)/10),z))$coefficients; keep("gapsep",z); cat("change per decade",m[2,1],"SE",m[2,2],"p",m[2,4],"\n")
}
if(part%in%c("slope1","slope2","slope3")) {   # the effect of both Elos may change over the years (straight line and curve); the drift is then read at one Elo, c
  c0 <- c(slope1=2200,slope2=2000,slope3=1800)[[part]]; int <- function(x) {t <- (x$year-2012)/10; e <- (x$elo-c0)/100; o <- (x$opp_elo-c0)/100; cbind(et=e*t,ot=o*t,ett=e*t^2,ott=o*t^2)}
  k <- drift(d,extra=termA)$scale; h <- function(m,x,e,y) {f <- drift(x,extra=e,scale=k); v <- w(m,f,y)[,elo:=c0]; v}
  keep(part,rbind(h("Version A",d,function(x) cbind(termA(x),int(x)),2005:2026),h("Version B",d,function(x) cbind(termB(x),int(x)),2005:2026),h("Lumbra alone",d[tw==0],int,2005:2025),h("TWIC alone",d[tw==1],int,2012:2026)))
}
if(part=="equal") {
  bn <- c("a40","a50","a60","a70"); eq <- function(m,x) {yr <- sort(unique(x$year)); f <- ols(x,function(x) {A <- as.character(cut(x$age,c(25,40,50,60,70,91),right=FALSE,labels=c("a25",bn))); cbind(one=1,elos(x),white=x$white,ol=x$opp_loss,dum(A,bn,""),dum(x$year,yr[-1],"y"))},"loss",bn)
    k <- -(f$b[["e"]]+2*f$b[["e2"]]*mean((x$elo-2200)/100))/100; data.table(games=m,band=c("40-49","50-59","60-69","70+"),elo=-f$b[bn]/k,se=sqrt(diag(f$V))/k)}
  keep("equal",rbind(eq("Lumbra, 1995-2014",l[new==FALSE]),eq("Lumbra, 2015-2025",l[new==TRUE]),eq("TWIC, 2012-2026",d[tw==1])))
}
if(part%in%names(sets)) {   # decline of the same player; the gap between the sources is free in every year
  z <- sets[[part]]; x <- d[year%between%as.numeric(z[2:3])&(is.na(z[4])|tw==as.numeric(z[4]))]; if(part=="dec9") x <- x[link=="id"]; rm(d,l); invisible(gc()); u <- uniqueN(x$tw)>1; yr <- sort(unique(x$year)); Lc <- rbind(diag(4),c(-1,0,1,0))
  two <- function(W,x) {q <- 0; for(i in pieces(x$g)) q <- q+crossprod(rowsum(W[i,],x$g[i],reorder=FALSE)); q+crossprod(rowsum(W,x$p))-crossprod(W)}
  k <- -ols(x,function(x) cbind(one=1,elo=x$elo,oe=x$opp_elo,ol=x$opp_loss,if(u) termB(x),ab(x$age),dum(x$year,yr[-1],"y")),"loss","elo")$b[["elo"]]
  f <- ols(x,function(x) cbind(ab(x$age),oe=x$opp_elo/100,ol=x$opp_loss,if(u) free(x),dum(x$year,yr[-1],"y")),"loss",bd,TRUE,TRUE); r <- ols(x,function(x) cbind(ab(x$age),dum(x$year,yr[-1],"y")),"elo",bd,TRUE,TRUE)
  o <- function(w,b,V) data.table(games=z[1],measure=w,band=c("40s","50s","60s","70+","60s minus 40s"),decline=as.vector(Lc%*%b),se=sqrt(diag(Lc%*%V%*%t(Lc))),player_games=f$n,players=f$players,n_games=f$games)
  keep(part,rbind(o("Engine",-f$b[bd]/k,f$V/k^2),o("Rating",r$b[bd],r$V),o("Engine minus rating",-f$b[bd]/k-r$b[bd],two(-f$rows/k-r$rows,x))))
}
if(startsWith(part,"period")) {   # drift by period in Lumbra alone: one collection, no joining
  P3 <- list(`1995-2004`=1995:2004,`2005-2014`=2005:2014,`2015-2025`=2015:2025); pr <- function(m,f) rbindlist(lapply(names(P3),function(n) {t <- trend(m,sub(f,P3[[n]])); data.table(check=m,years=n,per_decade=t$drift_decade,se=pmax(t$se,t$se_years))}))
  if(part=="period1") {B <- drift(d,extra=termB); tt <- function(n,y) {t <- trend(n,sub(B,y)); data.table(check="Both, version B",years=n,per_decade=t$drift_decade,se=pmax(t$se,t$se_years))}; old <- l[,.(y0=min(year)),by=p][y0<=2000,p]
    keep(part,rbind(tt("1995-2004",1995:2004),tt("2005-2014",2005:2014),tt("2015-2026",2015:2026),tt("2005-2026",2005:2026),tt("1995-2026",1995:2026),pr("All",drift(l)),pr("Both players 2200 or more",drift(l[elo>=2200&opp_elo>=2200])),pr("Players already in the games by 2000",drift(l[p%in%old]))))}
  if(part=="period2") keep(part,rbind(pr("Moves 31-100 only",drift(l[moves_late>=10],"loss_late")),pr("Without probable transcription errors",drift(l[run<6])),pr("Without games where one side loses 5 points or more",drift(l[loss<5&opp_loss<5])),pr("Players found by FIDE ID",drift(l[link=="id"])),pr("Players found by name",drift(l[link!="id"]))))
}
if(part=="own") {   # the same player from one year to the next, no reference group: as in R/mq_lumbra_review.R, with Lumbra alone and its own drift of each year
  yv <- fread(file.path(RES,"years.csv")); full <- function(g) {x <- ages(g); x[,1] <- x[,1]-40; x}; bf <- paste0("a",c(25,40,50,60,70)); fl <- drift(l); l[,adj:=yv$lumbra[match(year,yv$year)]-yv$lumbra[yv$year==2012]]
  one <- function(m,y) {x <- l[year%in%y]; t <- trend(m,sub(fl,y)); sd <- max(t$se,t$se_years)/10; X <- function(e) function(x) cbind(full(x$age),oe=(x$opp_elo+x$adj+e*(x$year-2012))/100); yr <- sort(unique(x$year))
    k <- -ols(x,function(x) cbind(one=1,elo=x$elo,oe=x$opp_elo,ol=x$opp_loss,ab(x$age),dum(x$year,yr[-1],"y")),"loss","elo")$b[["elo"]]; f <- ols(x,X(0),"loss",bf,TRUE); h <- ols(x,X(1),"loss",bf,TRUE); by <- -(h$b[bf]-f$b[bf])/k; r <- ols(x,function(x) cbind(full(x$age)),"elo",bf,TRUE); n <- c("25-39","40s","50s","60s","70+")
    rbind(data.table(games=m,measure="Quality of the moves",band=n,change=-f$b[bf]/k,se=sqrt(diag(f$V)/k^2+(by*sd)^2)),data.table(games=m,measure="Rating",band=n,change=r$b[bf],se=sqrt(diag(r$V))))}
  keep("own",rbind(one("1995-2004",1995:2004),one("2005-2014",2005:2014),one("2015-2025",2015:2025)))
}
if(part=="save2") {
  r <- function(n) fread(file.path(RES,paste0(n,".csv"))); W <- function(n,x) {i <- names(x)[sapply(x,is.double)]; fwrite(copy(x)[,(i):=lapply(.SD,round,4),.SDcols=i],paste0("intermediate/mq_2015_",n,".csv")); x}
  a <- rbindlist(lapply(names(sets),r)); q <- fread("intermediate/mq_age_decline.csv")[measure=="Games at both budgets: 25,000 minus 1,000",.(band,gap=decline,gse=se)]   # correction of S4, section 6.4
  e <- merge(a[measure!="Rating"],q,by="band",sort=FALSE)[,`:=`(measure=paste(base::sub("Engine","Engine corrected to 25,000 nodes",measure)),decline=decline+gap,se=sqrt(se^2+gse^2))][,c("gap","gse"):=NULL]
  a <- W("decline",rbind(a,e)[,`:=`(low=decline-1.96*se,high=decline+1.96*se)]); print(dcast(a[,.(games,measure,band=factor(band,unique(a$band)),v=sprintf("%.1f [%.1f, %.1f]",decline,low,high))],games+measure~band,value.var="v"))
  W("period",rbind(r("period1"),r("period2"))); for(n in c("size","totals","level","equal","own")) W(n,r(n))
  W("gap_alone",r("gapsep")); k <- fread("intermediate/mq_2015_cohort.csv")[trend=="Version B, 2005-2026",.(controls,k70=cohort70,kse=sqrt(se^2-fread("intermediate/mq_2015_trend.csv")[check=="Version B, 2005-2026",se]^2))]   # k(70) under drift0
  k[,k70:=k70+fread("intermediate/mq_2015_trend.csv")[check=="Version B, 2005-2026",change]]; h <- rbindlist(lapply(1:3,function(i) r(paste0("slope",i)))); h <- W("slope",k[,cbind(h,cohort70=k70-h$change,cohort_se=sqrt(kse^2+h$se^2)),by=controls])
  print(h[,.(controls,check,elo,trend=sprintf("%.1f [%.1f, %.1f]",change,change-1.96*se,change+1.96*se),cohort=sprintf("%.1f [%.1f, %.1f]",cohort70,cohort70-1.96*cohort_se,cohort70+1.96*cohort_se))])
}
if(part=="save") {  # analyses 4 and 6, for version ver
  r <- function(n) fread(file.path(RES,paste0(n,".csv"))); W <- function(n,x) {i <- names(x)[sapply(x,is.double)]; fwrite(copy(x)[,(i):=lapply(.SD,round,4),.SDcols=i],paste0("intermediate/mq_2015_",n,".csv")); x}
  z <- rbind(r("main")[,set:="main"],rbindlist(lapply(paste0("chk",1:4,ver),r))[,set:=fifelse(check=="Main","main","check")],rbindlist(lapply(paste0("age",1:2,ver),r))[,set:="age"]); W("trend",z); W("gap_years",r("gap_years")); W("gap_change",r("gap_change")); W("years",r("years"))
  k <- rbindlist(lapply(c(none="",`rating and entry`="_lag_entry"),function(x) fread(file.path(root,"data",paste0("decline40_effects",x,".csv")))[group=="Pooled"&model=="base"&quantity=="cohort_slope"&variant=="drift0"&age==70,.(k70=value,kse=(hi-lo)/3.92)]),idcol="controls")
  h <- W("cohort",k[,.(set=z$set,trend=z$check,cohort70=k70-z$change,se=sqrt(kse^2+z$se^2)),by=controls][,`:=`(low=cohort70-1.96*se,high=cohort70+1.96*se)]); print(h[,.(controls,set,trend,v=sprintf("%.1f [%.1f, %.1f]",cohort70,low,high),below0=high<0)])
  cat("checks that exclude zero:\n"); print(h[set=="check"&!grepl("Lumbra alone",trend),.(yes=sum(high<0),of=.N),by=controls])
  g <- z[set=="age"]; f <- function(s) {a <- g[check==paste0("70+",s)]; b <- g[check==paste0("40-49",s)]; v <- a$change-b$change; e <- sqrt(a$se^2+b$se^2); data.table(difference=paste0("70+ minus 40-49",s),v,se=e,low=v-1.96*e,high=v+1.96*e)}; print(W("age_difference",rbind(f(""),f(", without 2020 and 2021"),f(", Lumbra alone"))))
}
