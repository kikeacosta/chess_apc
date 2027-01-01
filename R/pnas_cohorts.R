# Do later generations rise faster or decline faster? The question of Strittmatter, Sunde & Zegners (2020, PNAS, Figure 4)
# asked of our games of 1995-2026, with their measure: the share of moves equal to the engine's choice.
#
# Usage: Rscript R/pnas_cohorts.R [root=.] [prep|fit1|fit2|fit|test]   (fit1 and fit2 can run at the same time; then fit)
# Reads  data/move_quality_lumbra_2015/loss_{lumbra,lumbra15,twic}.csv.gz (games of 1995-2026, same opening filter), without the
#        correspondence and online games (function `remote` of R/mq_lumbra_review_2015.R); fit also intermediate/mq_2015_years.csv
# Writes data/pnas_cohorts_2015.rds (prep) and intermediate/pnas_cohorts.csv (fit)
#
# Two generations ten years apart are followed through the same ages: for ages 60-70, those who turned 60 in 1995-2004
# and those who turned 60 in 2005-2014. For each window of ages and generation,
#   share = player + age (a straight line for each generation) + white + number of moves + database [+ opponent's Elo]
# (database: its gap with the other one is free in every year, as in S4, section 11.5; 2026, only in TWIC, takes that of 2025)
# gives the change from the first to the last age of the window, inside the same player.
# The later generation lives each window ten years later, so its line also holds what changed for everybody. That is the
# same in every window, because the calendar years are the same: subtracting the difference found at ages 40-50 takes it
# out. What is left assumes that calendar time changed the pace equally at every age (anchor40 in S2),
# which the drift of the Elo scale puts in doubt (S4, section 11.5). So both differences are reported.
suppressPackageStartupMessages(library(data.table)); setDTthreads(2); options(width=170)
a <- commandArgs(TRUE); root <- if(length(a)) a[1] else "."; part <- if(length(a)>1) a[2] else "fit"; P <- file.path(root,"data/pnas_cohorts_2015.rds")
W <- list("18-28"=18,"30-40"=30,"40-50"=40,"50-60"=50,"60-70"=60,"70-80"=70)
if(part=="prep") {
  k <- c("game_id","white","year","date","id","link","elo","age","opp_elo","moves","moves_all","best","loss","opp_loss","run")
  rd <- function(s) {x <- fread(file.path(root,"data/move_quality_lumbra_2015",paste0("loss_",s,".csv.gz")),select=k,colClasses=list(character=c("game_id","id","date"))); x[moves>=10&age%between%c(12,90)&!is.na(elo)&!is.na(opp_elo)][,tw:=as.numeric(s=="twic")]}
  for(e in parse("R/mq_lumbra_review_2015.R")) if(is.call(e)&&identical(e[[1]],as.name("<-"))&&identical(e[[2]],as.name("remote"))) eval(e)
  out <- unlist(lapply(c("move_quality_lumbra/sample.csv.gz","move_quality_lumbra_2015/sample.csv.gz","move_quality_panel/sample.csv.gz","move_quality_panel/extension.csv.gz"),function(f) fread(file.path(root,"data",f),select=c("game_id","event","site"),colClasses=list(character="game_id"),encoding="UTF-8")[remote(event,site),game_id]))
  d <- rbind(rd("lumbra"),rd("lumbra15"),rd("twic")); cat("not over the board, left out:",uniqueN(d$game_id[d$game_id%in%out]),"games\n"); d <- d[!game_id%in%out]; for(v in c("elo","opp_elo")) set(d,j=v,value=as.numeric(d[[v]]))
  new <- gsub(".","-",d$date,fixed=TRUE)>="2024-03-01"; for(v in c("elo","opp_elo")) {i <- which(new&d[[v]]<2000); set(d,i=i,j=v,value=(d[[v]][i]-800)/0.6)}
  d[,`:=`(g=.GRP),by=game_id]; d[,p:=.GRP,by=id]; d[,`:=`(best=100*best,white=as.numeric(white),byid=link=="id")][,c("game_id","id","date","link"):=NULL]
  saveRDS(d,P,compress=FALSE); cat(nrow(d),"player-games,",uniqueN(d$p),"players\n"); print(d[,.N,keyby=.(tw,period=cut(year,c(1994,2004,2014,2026)))]); quit()
}
gap <- function(x,tw) {if(tw=="none"||uniqueN(x$tw)<2) return(NULL); if(tw=="one") return(cbind(tw=x$tw)); sh <- sort(intersect(unique(x$year[x$tw==1]),unique(x$year[x$tw==0]))); outer(pmin(pmax(x$year,min(sh)),max(sh)),sh,"==")*x$tw}
fit <- function(d,a0,y,opp,tw="free") {
  x <- d[age>=a0&age<=a0+10]; s <- x$year-x$age+a0; x[,gen:=fcase(s%between%c(1995,2004),1L,s%between%c(2005,2014),2L)]; x <- x[!is.na(gen)&!is.na(get(y))]; x <- x[,if(uniqueN(age)>1L) .SD,by=p]
  X <- cbind(g1=(x$gen==1)*(x$age-a0)/10,g2=(x$gen==2)*(x$age-a0)/10,white=x$white,nm=x$moves_all/10,if(opp) cbind(opp=x$opp_elo/100),gap(x,tw))
  q <- match(x$p,unique(x$p)); n <- tabulate(q); dm <- function(m) {m <- as.matrix(m); m-(rowsum(m,q)/n)[q,,drop=FALSE]}; X <- dm(X); z <- dm(x[[y]]); B <- solve(crossprod(X)); b <- drop(B%*%crossprod(X,z)); w <- (X*drop(z-X%*%b))%*%B[,1:2]
  pp <- rowsum(w,x$p); list(b=b[1:2],psi=pp,extra=crossprod(rowsum(w,x$g))-crossprod(w),n=x[,.N,keyby=gen]$N,players=x[,uniqueN(p),keyby=gen]$V1,coef=b)
}
# change of each generation over the window, later minus earlier, and that difference minus the one at 40-50
all_windows <- function(d,lab,y="best",opp=TRUE,tw="free",sign=1) {
  F <- lapply(W,function(a0) fit(d,a0,y,opp,tw)); r <- F[["40-50"]]
  rbindlist(lapply(names(W),function(k) {f <- F[[k]]; V <- crossprod(f$psi)+f$extra; D <- c(-1,1); e <- sum(D*f$b); o <- drop(f$psi%*%D); ro <- drop(r$psi%*%D); ov <- intersect(rownames(f$psi),rownames(r$psi)); o <- setNames(o,rownames(f$psi)); ro <- setNames(ro,rownames(r$psi))
    v1 <- drop(D%*%V%*%D); v2 <- v1+drop(D%*%(crossprod(r$psi)+r$extra)%*%D)-2*sum(o[ov]*ro[ov])
    data.table(version=lab,ages=k,earlier=sign*f$b[1],earlier_se=sqrt(V[1,1]),later=sign*f$b[2],later_se=sqrt(V[2,2]),difference=sign*e,difference_se=sqrt(v1),beyond_40_50=if(k=="40-50") NA else sign*(e-sum(D*r$b)),beyond_se=if(k=="40-50") NA else sqrt(v2),player_games_1=f$n[1],player_games_2=f$n[2],players_1=f$players[1],players_2=f$players[2])}))
}
ci <- function(e,s,k=1) ifelse(is.na(e),"",sprintf("%.1f [%.1f, %.1f]",k*e,k*(e-1.96*s),k*(e+1.96*s)))
if(part=="test") {   # known truth: later generations lose 1 point more at 60-70 and rise 2 more at 18-28; everyone gains 0.5 a decade more from 2010
  set.seed(1); n <- 12000; by <- sample(1920:1996,n,TRUE); lev <- rnorm(n,50,4); d <- data.table(p=sample(n,1.2e6,TRUE),year=sample(1995:2026,1.2e6,TRUE)); d[,`:=`(age=year-by[p],g=.I%/%2L,white=.I%%2,moves_all=sample(15:60,.N,TRUE),opp_elo=rnorm(.N,2200,150),tw=as.numeric(year>2013|(year>2011&runif(.N)<.5)))]; d <- d[age%between%c(12,90)]
  gen <- (by[d$p]-1950)/10; h <- function(a,b) pmin(pmax(d$age-a,0),b-a)/10; d[,best:=lev[p]+3*h(18,28)-.3*h(50,60)-h(60,70)-2*h(70,90)+gen*(2*h(18,28)-h(60,70))+(year-1995)/10+.25*((year-1995)/10)^2-.4*(opp_elo-2200)/100+.6*tw+rnorm(.N,0,10)]
  r <- all_windows(d,"test"); print(r[,.(ages,earlier=ci(earlier,earlier_se),later=ci(later,later_se),difference=ci(difference,difference_se),beyond=ci(beyond_40_50,beyond_se))]); cat("planted beyond 40-50: 18-28 +2, 60-70 -1, others 0; everybody +0.5\n"); quit()
}
half <- function(i) file.path(root,"data",paste0("pnas_cohorts_2015_fit",i,".rds"))
if(part%in%c("fit1","fit2")) {
  d <- readRDS(P)
  if(part=="fit1") {
    yv <- fread("intermediate/mq_2015_years.csv"); dr <- copy(d)[,opp_elo:=opp_elo+yv$B[match(year,yv$year)]]      # the opponent's Elo on the scale of 1995
    R <- all_windows(dr,"opponent's Elo corrected for drift"); rm(dr); invisible(gc())
    R <- rbind(all_windows(d,"with the opponent's Elo"),all_windows(d,"their equation",opp=FALSE),R,all_windows(d,"one gap between databases for all years",tw="one"),all_windows(d,"without a term for the database",tw="none"))
    k <- NULL
  } else {
    set.seed(1); s <- d[age>=25][sample(.N,7e5)]
    slope <- function(y) {X <- cbind(1,s$elo/100,s$opp_elo/100,s$white,s$moves_all,s$tw,pmin(s$age,40),pmax(s$age-40,0),outer(s$year,1996:2026,"==")*1); solve(crossprod(X),crossprod(X,s[[y]]))[2]}
    k <- c(slope("best"),-slope("loss"))
    R <- rbind(all_windows(d[tw==0],"Lumbra alone"),all_windows(d[byid==TRUE],"players found by FIDE ID"),all_windows(d[is.na(run)|run<6],"without probable transcription errors"),
               all_windows(d[elo>=2200],"rated 2200 or more"),all_windows(d[elo<2200],"rated under 2200"),all_windows(d,"loss instead of best moves",y="loss",sign=-1))
  }
  saveRDS(list(R=R,k=k),half(substr(part,4,4))); quit()
}
h1 <- readRDS(half(1)); h2 <- readRDS(half(2)); R <- rbind(h1$R,h2$R); k <- h2$k[1]; kl <- h2$k[2]
cat("100 Elo between players:",round(k,2),"points of % best moves;",round(kl,3),"points of loss\n")
R[,elo_100:=fifelse(version=="loss instead of best moves",kl,k)]
for(v in unique(R$version)) {cat("\n",v,": change over ten years of age, points\n",sep=""); print(R[version==v,.(ages,earlier=ci(earlier,earlier_se,if(v=="loss instead of best moves") 10 else 1),later=ci(later,later_se,if(v=="loss instead of best moves") 10 else 1),difference_elo=ci(difference,difference_se,100/elo_100),beyond_elo=ci(beyond_40_50,beyond_se,100/elo_100),players_1,players_2)])}
num <- setdiff(names(R)[sapply(R,is.double)],character()); fwrite(R[,(num):=lapply(.SD,round,4),.SDcols=num],"intermediate/pnas_cohorts.csv")
