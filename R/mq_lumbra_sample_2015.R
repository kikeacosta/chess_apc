# Games of Lumbra's Gigabase to score with the engine, 2015-2025: all that are not in TWIC and meet the requirements of
# R/mq_lumbra_sample.R, with the players found as in R/lumbra_link.R. Rules: intermediate/mq_lumbra_2015_rules.md
# Usage: Rscript R/mq_lumbra_sample_2015.R WORK ROOT 2015-2019   (and 2020-2024, 2025: one archive at a time; WORK holds
#        lumbra/<period>.tsv.gz from py/lumbra_headers.sh), then   Rscript R/mq_lumbra_sample_2015.R WORK ROOT draw
# Output ROOT/data/move_quality_lumbra_2015/{sample.csv.gz, id_<period>.txt}
suppressPackageStartupMessages({library(data.table);library(arrow);library(stringi)}); setDTthreads(4); options(width=170)
a <- commandArgs(TRUE); S <- a[1]; R <- a[2]; P <- a[3]; out <- file.path(R,"data/move_quality_lumbra_2015"); dir.create(out,FALSE)
if(P!="draw") {
  Y <- as.integer(range(strsplit(P,"-")[[1]])); uniq <- function(x,f) {u <- unique(x); f(u)[match(x,u)]}
  g <- fread(cmd=paste0("gzip -dc '",S,"/lumbra/",P,".tsv.gz'"),sep="\t",quote="",header=TRUE,colClasses="character",encoding="UTF-8",showProgress=FALSE,drop=c("IdentityEvidenceWhite","IdentityEvidenceBlack"))
  setnames(g,c("event","site","date","round","white","black","result","ply","welo","belo","wid","bid","source","tc","dedup"))
  for(v in c("ply","welo","belo","wid","bid")) {x <- suppressWarnings(as.integer(g[[v]])); x[x==0L] <- NA; set(g,j=v,value=x)}
  g[,year:=as.integer(substr(date,1,4))]; cat(P,"read",nrow(g),"\n"); g <- g[year%between%Y]
  other <- "960|freestyle|fischer random|bullet|blitz|titled tue|speed ?chess|armageddon|rapid|rpd|\\bquick|blindfold|simul|corr|schnell|rapide|aktiv|active|online|hybrid|internet|lichess|chess\\.com|chess24|playchess"
  g <- g[!grepl("\\bINT$",site)&!tc%in%c("Rapid","Blitz","Bullet")&!uniq(event,function(x) grepl(other,tolower(x)))]; cat("classical, over the board:",nrow(g),"\n")
  norm <- function(x) {x <- stri_trans_tolower(stri_trans_general(x,"Latin-ASCII")); x <- stri_replace_all_regex(stri_replace_all_regex(x,"[^a-z, ]"," ")," +"," "); stri_trim_both(stri_replace_all_regex(x," ?, ?",","))}
  pl <- as.data.table(read_parquet(file.path(R,"data/players.parquet"),col_select=c("player_id","fide_id","name","birth_year","sex","federation")))
  ry <- as.data.table(read_parquet(file.path(R,"data/ratings_yearly.parquet"),col_select=c("player_id","year","rating")))[year%between%c(Y[1],Y[2]+1L)]
  # the FIDE ID of the tag, else the exact name with a January rating (this year's or the next one's) within 100 points, if only one player fits
  idm <- unique(pl[!is.na(fide_id)&player_id==as.character(fide_id)],by="fide_id")[,.(id=as.integer(fide_id),player_id)]
  u <- rbind(g[,.(name=white,year,elo=welo,id=wid)],g[,.(name=black,year,elo=belo,id=bid)])[,.N,by=.(name,year,elo,id)][,k:=.I]
  u[idm,on="id",pid:=i.player_id]; u[!is.na(pid),link:="id"]
  q <- u[is.na(pid)&!is.na(elo)][,n:=uniq(name,norm)]; pl[,n:=norm(name)]; r2 <- merge(ry,pl[n%in%q$n&nzchar(n),.(player_id,n)],by="player_id"); r2 <- rbind(r2[,.(n,player_id,year,rating)],r2[,.(n,player_id,year=year-1L,rating)])
  cd <- unique(merge(q[,.(k,n,year,elo)],r2,by=c("n","year"),allow.cartesian=TRUE)[abs(rating-elo)<=100,.(k,player_id)])[,if(.N==1L) .SD,by=k]
  u[cd,on="k",`:=`(pid=i.player_id,link="name")]; u[pl,on=.(pid=player_id),`:=`(b=i.birth_year,sex=i.sex,fed=i.federation)]
  g[u,on=.(white=name,year,welo=elo,wid=id),`:=`(wp=i.pid,wb=i.b,wsex=i.sex,wfed=i.fed,wlink=i.link)]; g[u,on=.(black=name,year,belo=elo,bid=id),`:=`(bp=i.pid,bb=i.b,bsex=i.sex,bfed=i.fed,blink=i.link)]
  g[,dt:=as.IDate(gsub(".","-",date,fixed=TRUE),optional=TRUE)]
  g <- g[result%in%c("1-0","0-1","1/2-1/2")&!is.na(welo)&!is.na(belo)&!is.na(wb)&!is.na(bb)&ply>=39&wp!=bp]; cat("meet the requirements:",nrow(g),"\n")
  setorder(g,wp,bp,year,result,ply,dedup); n <- nrow(g); g <- g[!(ply-shift(ply,fill=-99L)<=4&wp==shift(wp,fill="")&bp==shift(bp,fill="")&year==shift(year,fill=0L)&result==shift(result,fill=""))]; g <- unique(g,by="dedup"); cat("the same game twice:",n-nrow(g),"\n")
  league <- "TCh|4NCL|liga|league|bundes|nat(ional)? ?[0-9ab]|division|div[ .]?[0-9]|season|20[0-9]{2}-[0-9]{2}\\b"; o <- g[!is.na(dt)&!grepl(league,event,ignore.case=TRUE)&!grepl("-01-01$",dt)]
  d <- rbind(o[,.(event,date,p=wp)],o[,.(event,date,p=bp)])[,.N,by=.(event,date,p)][N>=3]
  rap <- unique(c(o[d,on=.(event,date,wp=p),dedup,nomatch=NULL],o[d,on=.(event,date,bp=p),dedup,nomatch=NULL])); g <- g[!dedup%in%rap]; cat("probable rapid out:",length(rap),"\n")
  t <- as.data.table(read_parquet(file.path(R,"data/twic_games.parquet"),col_select=c("date","white_fide_id","black_fide_id","result")))[year(date)%between%c(Y[1]-1L,Y[2]+1L)]
  m <- merge(g[,.(dedup,wp,bp,result,dt,year)],t[,.(wp=as.character(white_fide_id),bp=as.character(black_fide_id),tr=result,td=date)],by=c("wp","bp"),allow.cartesian=TRUE)
  m <- m[(result==tr&((is.na(dt)&year(td)==year)|abs(as.integer(dt-td))<=30))|(!is.na(dt)&abs(as.integer(dt-td))<=3)]; g <- g[!dedup%in%m$dedup]; cat("already in TWIC:",uniqueN(m$dedup),"\n")
  g <- g[(year-wb)%between%c(25,95)|(year-bb)%between%c(25,95)][,period:=P]; cat("eligible:",nrow(g),"\n"); saveRDS(g,file.path(S,paste0("eligible_",P,".rds"))); quit()
}
if(file.exists(file.path(out,"sample.csv.gz"))) stop("sample.csv.gz exists; delete it by hand to draw again")
g <- unique(rbindlist(lapply(c("2015-2019","2020-2024","2025"),function(p) readRDS(file.path(S,paste0("eligible_",p,".rds"))))),by="dedup")
setorder(g,year,dedup); set.seed(20261230); g[,r:=sample(.N),by=year]; g[,z:=runif(.N)]; setorder(g,r,z); g[,order:=.I]
s <- g[,.(order,game_id=paste0("L",dedup),year,date,event,site,round,white,black,result,ply,source,period,white_player=wp,black_player=bp,white_elo=welo,black_elo=belo,white_birth_year=wb,black_birth_year=bb,white_sex=wsex,black_sex=bsex,white_fed=wfed,black_fed=bfed,white_link=wlink,black_link=blink)]
old <- fread(file.path(R,"data/move_quality_lumbra/sample.csv.gz"),select="game_id",colClasses="character")$game_id; cat("also in the 1995-2014 sample:",sum(s$game_id%in%old),"\n"); stopifnot(!any(s$game_id%in%old),!anyDuplicated(s$game_id))
fwrite(s,file.path(out,"sample.csv.gz")); for(p in unique(g$period)) fwrite(g[period==p,.(dedup,order)],file.path(out,paste0("id_",p,".txt")),sep="\t",col.names=FALSE)
b <- rbind(s[,.(year,age=year-white_birth_year,p=white_player,elo=white_elo)],s[,.(year,age=year-black_birth_year,p=black_player,elo=black_elo)])[age%between%c(25,95)]
cat("drawn:",nrow(s),"\n"); print(s[,.N,keyby=year]); print(b[,.(player_games=.N,players=uniqueN(p),elo=round(mean(elo))),keyby=.(band=cut(age,c(25,40,50,60,70,96),right=FALSE))])
