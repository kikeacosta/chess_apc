# In which part of the game does age show? The model of R/mq_panel_age.R, stretch by stretch of the game.
#
# Usage: Rscript R/mq_phase_fit.R [root=.] [part=main|checks]
# Reads  data/move_quality_panel/loss_phase.csv.gz (R/mq_phase_build.R), sample.csv.gz, extension.csv.gz
# Writes intermediate/mq_phase_<part>.csv      yearly decline by age band and stretch, the total from 40 to 75, and differences between stretches
#        intermediate/mq_phase_scale.csv       (main) moves, loss and value of 100 Elo in each stretch
#
#   loss in the stretch = player + year + age bands + opponent's Elo + opponent's loss in the same stretch
# weighted by the number of moves. As in S4, section 6, each band gives the yearly change on top of ages 25-39, in Elo.
# Points are turned into Elo with the difference between players of different Elo in the same stretch: 100 Elo are not
# worth the same number of points in every stretch, so points alone would not be comparable.
# Few games get to move 41, and those that do may be special. So stretches are compared inside the same games: only
# games where both players have 5 or more moves that count in the two stretches. What is special about a game, a player
# or a year for all stretches alike then cancels out.
suppressPackageStartupMessages(library(data.table)); setDTthreads(4); options(width=170)
a <- commandArgs(TRUE); root <- if(length(a)) a[1] else "."; part <- if(length(a)>1) a[2] else "main"; dir <- file.path(root,"data/move_quality_panel")
k <- c("game_id","date","year","white_fide_id","black_fide_id","white_elo","black_elo","white_birth_year","black_birth_year")
g <- unique(rbindlist(lapply(c("sample.csv.gz","extension.csv.gz"),function(x) fread(file.path(dir,x),select=k))),by="game_id")
d <- fread(file.path(dir,"loss_phase.csv.gz")); i <- match(d$game_id,g$game_id); w <- d$white
d[,`:=`(year=g$year[i],id=fifelse(w,g$white_fide_id[i],g$black_fide_id[i]),elo=as.numeric(fifelse(w,g$white_elo[i],g$black_elo[i])),opp_elo=as.numeric(fifelse(w,g$black_elo[i],g$white_elo[i])),age=g$year[i]-fifelse(w,g$white_birth_year[i],g$black_birth_year[i]))]
new <- g$date[i]>="2024-03-01"; d[new&elo<2000,elo:=(elo-800)/0.6]; d[new&opp_elo<2000,opp_elo:=(opp_elo-800)/0.6]; rm(g,i,w,new)   # FIDE's rise of March 2024, undone
# stretches: early 10-30 (1+2), middle 31-40 (3), late 41-100 (4+5)
E <- list("10-20"=1,"21-30"=2,"31-40"=3,"41-60"=4,"61-100"=5,"10-30"=1:2,"41-100"=4:5)
sum_of <- function(v,s) Reduce(`+`,lapply(E[[s]],function(j) d[[paste0(v,j)]]))
o <- d[,.(game_id,white)][d[,.(game_id,white=!white,r=.I)],on=.(game_id,white),nomatch=NULL]; opp <- integer(nrow(d)); opp[d[o,on=.(game_id,white),which=TRUE]] <- o$r; opp[opp==0L] <- NA; rm(o)
ok0 <- d$age>=25&d$age<=90&!is.na(d$age)&!is.na(opp)&!is.na(d$elo)&!is.na(d$opp_elo)
bands <- c("40s","50s","60s","70+"); banded <- function(age) {x <- cbind(pmin(pmax(age-40,0),10),pmin(pmax(age-50,0),10),pmin(pmax(age-60,0),10),pmax(age-70,0)); colnames(x) <- bands; x}

# one stretch on the rows `r`; y = "l" loss, "h" best moves missed, "s" serious errors. Rows' contributions are kept for the errors.
fit <- function(r,s,y="l",level=FALSE) {
  n <- sum_of("n",s); v <- sum_of(y,s); q <- 100*(if(y=="h") 1-v/n else v/n); z <- q[r]; w <- n[r]; id <- d$id[r]; B <- banded(d$age[r])
  Y <- outer(d$year[r],sort(unique(d$year[r]))[-1],"==")*1; ctl <- cbind(d$opp_elo[r]/100,q[opp[r]]); if(level) {b <- sum_of("b",s)/n; ctl <- cbind(ctl,b[r],w,b[r]^2)}
  X <- cbind(1,d$elo[r]/100,ctl,B,Y); sc <- -solve(crossprod(X*w,X),crossprod(X*w,z))[2]                    # points for 100 Elo between players
  X <- cbind(B,ctl,Y); p <- match(id,unique(id)); W <- as.vector(rowsum(w,p)); dm <- function(m) {m <- as.matrix(m); m-(rowsum(m*w,p)/W)[p,,drop=FALSE]}
  X <- dm(X); zz <- dm(z); V <- solve(crossprod(X*w,X)); b <- drop(V%*%crossprod(X*w,zz)); u <- drop(zz-X%*%b)
  list(b=-b[1:4]/sc*100,psi=-((X*(u*w))%*%V[,1:4])/sc*100,scale=sc,mean=sum(z*w)/sum(w),moves=mean(w),n=length(r),players=length(W),r=r)
}
tab <- function(f,lab,...) {V <- crossprod(rowsum(f$psi,d$id[f$r]))+crossprod(rowsum(f$psi,d$game_id[f$r]))-crossprod(f$psi); L <- rbind(diag(4),c(-1,0,1,0),c(10,10,10,5)); e <- drop(L%*%f$b); s <- sqrt(diag(L%*%V%*%t(L)))
  data.table(what=lab,band=c(bands,"60s minus 40s","total 40 to 75"),decline=e,se=s,low=e-1.96*s,high=e+1.96*s,player_games=length(f$r),players=uniqueN(d$id[f$r]),aged_70=sum(d$age[f$r]>=70),...)}
rows <- function(ss,m=5) {ok <- ok0; for(s in ss) {n <- sum_of("n",s); ok <- ok&n>=m&n[opp]>=m}; which(ok)}
minus <- function(a,b) list(b=a$b-b$b,psi=a$psi-b$psi,r=a$r)
show <- function(r) print(dcast(r[,.(what=factor(what,unique(what)),band=factor(band,unique(band)),v=sprintf("%.1f [%.1f, %.1f]",decline,low,high))],what~band,value.var="v"))
out <- list(); add <- function(f,lab) out[[length(out)+1]] <<- tab(f,lab)
if(part=="main") {
  S <- list(); for(s in names(E)[1:5]) {f <- fit(rows(s),s); add(f,paste("moves",s)); S[[s]] <- data.table(stretch=s,player_games=f$n,moves=f$moves,mean_loss=f$mean,points_100_elo=f$scale); rm(f); gc()}
  S <- rbindlist(S); print(S[,lapply(.SD,function(x) if(is.numeric(x)) round(x,3) else x)]); fwrite(S[,lapply(.SD,function(x) if(is.numeric(x)) round(x,4) else x)],"intermediate/mq_phase_scale.csv")
  for(q in list(c("10-30","31-40"),c("10-30","41-100"))) {r <- rows(q); a <- fit(r,q[1]); b <- fit(r,q[2]); l <- paste0("same games, ",q); add(a,paste(l[1],"(against",q[2],")")); add(b,l[2]); add(minus(b,a),paste(q[2],"minus",q[1])); rm(a,b); gc()}
} else {
  q <- c("10-30","41-100"); r <- rows(q); cmp <- function(lab,r,...) {a <- fit(r,q[1],...); b <- fit(r,q[2],...); add(a,paste0(lab,": ",q[1])); add(b,paste0(lab,": ",q[2])); add(minus(b,a),paste0(lab,": late minus early")); gc()}
  cmp("best moves",r,y="h"); cmp("serious errors",r,y="s"); cmp("same level of position",r,level=TRUE); cmp("until 2023",r[d$year[r]<=2023]); cmp("10+ moves in each",rows(q,10))
}
R <- rbindlist(out); show(R); print(unique(R[,.(what,player_games,players,aged_70)])); num <- c("decline","se","low","high"); fwrite(R[,(num):=lapply(.SD,round,3),.SDcols=num],paste0("intermediate/mq_phase_",part,".csv"))
