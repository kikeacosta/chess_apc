# The equation of Strittmatter, Sunde & Zegners (2020, PNAS) on our games, and beyond their age limit of 65.
#
# Usage: Rscript R/pnas_share_fit.R [root=.]
# Reads  data/move_quality_panel/share_pnas.csv.gz (R/pnas_share_build.R)
# Writes intermediate/pnas_share_{bands,pace,data}.csv
#
#   share of best moves = player + age band (35-44 = reference) + white + number of moves [+ opponent's Elo]
# The depth of the search is not in our files, so it is left out (it changes little in their data), and all our years
# fall in their last period, so their equation has no period term here. The change of a player then mixes age with
# anything that changes for everybody from 2012 to 2026. One effect per year removes that, but inside a player age and
# year advance together, so only changes of pace can be told: how much worse the slope is after 45 and after 65.
# The opponent matters: against a weaker one the best move is found more often, and players meet weaker ones as they age.
# But the same Elo stands for better play every year (R/mq_panel_drift.R), so the listed Elo of the opponent would make
# everybody look worse over time. "drift" puts it on the scale of 2012, as in R/mq_panel_age.R: the version to quote.
# Its standard errors do not include the uncertainty of the drift, so "low drift" repeats it with the smaller estimate.
suppressPackageStartupMessages(library(data.table)); setDTthreads(4); options(width=170)
a <- commandArgs(TRUE); root <- if(length(a)) a[1] else "."
d <- fread(file.path(root,"data/move_quality_panel/share_pnas.csv.gz")); d <- d[nmove>=20&n>=1&!is.na(age)&age%between%c(12,90)&!is.na(elo)&!is.na(opp_elo)]
# FIDE raised the ratings below 2000 in March 2024; undone, as in R/mq_panel_age.R
new <- d$date>="2024-03-01"; for(v in c("elo","opp_elo")) {set(d,j=v,value=as.numeric(d[[v]])); i <- which(new&d[[v]]<2000); set(d,i=i,j=v,value=(d[[v]][i]-800)/0.6)}
m <- fread("intermediate/mq_drift.csv")[measure=="Main"]; dr <- m$drift_decade/10; lowdr <- 6.2                                    # Elo a year; 62 a decade: S4, section 8
d[,`:=`(o_listed=opp_elo/100,o_drift=(opp_elo+dr*(year-2012))/100,o_low=(opp_elo+lowdr*(year-2012))/100)]; cat("drift, Elo a year:",round(dr,1),"\n")
o <- fread(file.path(root,"data/move_quality_panel/loss_1000_back.csv.gz"),select=c("game_id","white","moves","best"))[moves>=10]; d[o,on=.(game_id,white),ours:=100*i.best]; rm(o)
d[,total:=.N,by=id]; d <- d[total>=5]; d[,top:=max(elo)>=2500,by=id]; d[,nm:=(nmove-mean(nmove))/sd(nmove)]
B <- c("12-24","25-34","35-44","45-54","55-65","66-75","76-90"); band <- function(x) cut(x,c(11,24,34,44,54,65,75,90),labels=B)

# least squares with player effects; standard errors allow for the same player and for the same game
fit <- function(d,Z,y="best",opp="o_drift",year=FALSE) {
  X <- cbind(Z,white=d$white*1,nmove=d$nm); if(opp!="") X <- cbind(X,opp=d[[opp]])
  if(year) {yr <- sort(unique(d$year))[-1]; Y <- outer(d$year,yr,"==")*1; colnames(Y) <- paste0("y",yr); X <- cbind(X,Y[,-1])}   # one year less: the trend
  p <- match(d$id,unique(d$id)); n <- tabulate(p); dm <- function(m) {m <- as.matrix(m); m-(rowsum(m,p)/n)[p,,drop=FALSE]}
  A <- dm(X); r <- dm(d[[y]]); K <- solve(crossprod(A)); b <- drop(K%*%crossprod(A,r)); W <- A*drop(r-A%*%b); rm(X); j <- seq_len(ncol(Z))
  V <- K%*%(crossprod(rowsum(W,p))+crossprod(rowsum(W,match(d$game_id,unique(d$game_id))))-crossprod(W))%*%K
  list(b=b[j],V=V[j,j],n=nrow(d),players=length(n))
}
bz <- function(d) {X <- outer(as.character(band(d$age)),B[-3],"==")*1; colnames(X) <- B[-3]; X[,colSums(X)>0,drop=FALSE]}
kn <- c(25,35,45,65); hz <- function(d) {g <- d$age; cbind(s12=pmin(g,25),s25=pmin(pmax(g-25,0),10),s35=pmin(pmax(g-35,0),10),s45=pmin(pmax(g-45,0),20),s65=pmax(g-65,0))/10}
bands <- function(d,...) {f <- fit(d,bz(d),...); data.table(band=names(f$b),estimate=f$b,se=sqrt(diag(f$V)),n=f$n,players=f$players,games_in_band=as.integer(table(band(d$age))[names(f$b)]))}
# points per decade of age: the slope in each stretch (only without year effects) and the change of slope at 45 and at 65
pace <- function(d,year,...) {f <- fit(d,hz(d),year=year,...); L <- rbind("slope 35-45"=c(0,0,1,0,0),"slope 45-65"=c(0,0,0,1,0),"slope 65+"=c(0,0,0,0,1),"bend at 45"=c(0,0,-1,1,0),"bend at 65"=c(0,0,0,-1,1))
  if(max(d$age)<=65) stop("needs ages above 65"); o <- data.table(quantity=rownames(L),estimate=drop(L%*%f$b),se=sqrt(diag(L%*%f$V%*%t(L)))); if(year) o[4:5] else o}
# points of % best moves for 100 Elo between players of the same year and age band
slope <- function(d,y="best") {X <- cbind(1,d$elo/100,d$opp_elo/100,d$white,d$nm,outer(d$year,sort(unique(d$year))[-1],"==")*1,outer(as.character(band(d$age)),B[-3],"==")*1); X <- X[,colSums(abs(X))>0]; solve(crossprod(X),crossprod(X,d[[y]]))[2]}
S <- list("all players"=d,"reached 2500"=d[(top)])
D <- rbindlist(lapply(names(S),function(s) data.table(sample=s,player_games=nrow(S[[s]]),games=uniqueN(S[[s]]$game_id),players=uniqueN(S[[s]]$id),mean_best=mean(S[[s]]$best),mean_opt=mean(S[[s]]$opt),per_100_elo=slope(S[[s]]),aged_66=sum(S[[s]]$age>65))))
print(D[,lapply(.SD,function(x) if(is.numeric(x)) round(x,2) else x)])
run <- function(x,s,lab,...) bands(x,...)[,`:=`(sample=s,version=lab)]
V <- list("1 their equation"="","2 + opponent, listed Elo"="o_listed","3 + opponent, drift"="o_drift","4 + opponent, low drift"="o_low")
r <- rbindlist(lapply(names(S)[1:2],function(s) rbindlist(lapply(names(V),function(v) run(S[[s]],s,v,opp=V[[v]])))))
r <- rbind(r,run(d,"all players","5 as 1, their literal measure",y="opt",opp=""),run(d[!is.na(ours)],"all players","6 as 3, our choice of moves",y="ours"),run(d[!is.na(ours)],"all players","7 as 1, our choice of moves",y="ours",opp=""))
q <- rbindlist(lapply(names(S)[1:2],function(s) rbind(rbindlist(lapply(names(V),function(v) pace(S[[s]],FALSE,opp=V[[v]])[,`:=`(sample=s,version=v)])),pace(S[[s]],TRUE)[,`:=`(sample=s,version="8 as 3, one effect per year")])))
q[,`:=`(low=estimate-1.96*se,high=estimate+1.96*se,elo_per_year=estimate/D$per_100_elo[match(sample,D$sample)]*10)]
r[,elo:=estimate/D$per_100_elo[match(sub(",.*","",sample),D$sample)]*100][grepl("literal|our choice",version),elo:=NA]
r[,`:=`(low=estimate-1.96*se,high=estimate+1.96*se)]
cat("\nChange in % best moves of the same player, against ages 35-44\n"); print(dcast(r[,.(sample,version,band=factor(band,B),v=sprintf("%.1f [%.1f, %.1f]",estimate,low,high))],sample+version~band,value.var="v"))
cat("\nThe same in Elo\n"); print(dcast(r[!is.na(elo),.(sample,version,band=factor(band,B),v=round(elo))],sample+version~band,value.var="v")); print(unique(r[version=="1 their equation",.(sample,band,games_in_band)])[,dcast(.SD,sample~factor(band,B),value.var="games_in_band")])
fwrite(D,"intermediate/pnas_share_data.csv"); fwrite(r[,.(sample,version,band,estimate=round(estimate,3),se=round(se,3),low=round(low,3),high=round(high,3),elo=round(elo,1),player_games=n,players,games_in_band)],"intermediate/pnas_share_bands.csv")
cat("\nPace, in points of % best moves per decade of age\n"); print(q[,.(sample,version,quantity,estimate=round(estimate,2),low=round(low,2),high=round(high,2),elo_per_year=round(elo_per_year,1))])
fwrite(q[,.(sample,version,quantity,estimate=round(estimate,3),se=round(se,3),low=round(low,3),high=round(high,3),elo_per_year=round(elo_per_year,2))],"intermediate/pnas_share_pace.csv")
