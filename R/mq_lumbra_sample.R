# Games of Lumbra's Gigabase to score with the engine: 1995-2014, not in TWIC, same requirements as the TWIC games of S4.
# Order: random within each year, years interleaved, so any first part has the same number of games from every year.
# Usage: Rscript R/mq_lumbra_sample.R WORK ROOT [per_year=50000]   (after R/lumbra_link.R)
# Output ROOT/data/move_quality_lumbra/{sample.csv.gz, id_<period>.txt}
suppressPackageStartupMessages({library(data.table);library(arrow)})
a <- commandArgs(TRUE); S <- a[1]; R <- a[2]; per_year <- if(length(a)>2) as.integer(a[3]) else 50000L
out <- file.path(R,"data/move_quality_lumbra"); dir.create(out,showWarnings=FALSE)
if(file.exists(file.path(out,"sample.csv.gz"))) stop("sample.csv.gz exists; delete it by hand to draw again")
u <- as.data.table(read_parquet(file.path(S,"u.parquet"))); g <- as.data.table(read_parquet(file.path(S,"g.parquet")))[year>=1995]
pl <- as.data.table(read_parquet(file.path(R,"data/players.parquet"),col_select=c("player_id","birth_year","sex","federation")))
u[,pid:=fifelse(!is.na(pid_id),pid_id,fifelse(ex%in%TRUE,pid_nm,NA_character_))]   # surname + initial alone is wrong 3 times in 4
key <- merge(u[!is.na(pid),.(name,year,elo,id,pid,link=fifelse(!is.na(pid_id),"id","name"))],pl,by.x="pid",by.y="player_id")
g[key,on=.(white=name,year,welo=elo,wid=id),`:=`(wp=i.pid,wb=i.birth_year,wsex=i.sex,wfed=i.federation,wlink=i.link)]
g[key,on=.(black=name,year,belo=elo,bid=id),`:=`(bp=i.pid,bb=i.birth_year,bsex=i.sex,bfed=i.federation,blink=i.link)]
g[,dt:=as.IDate(gsub(".","-",date,fixed=TRUE),optional=TRUE)]
g <- g[std&res&!is.na(welo)&!is.na(belo)&!is.na(wb)&!is.na(bb)&ply>=39&wp!=bp]; cat("meet the requirements:",nrow(g),"\n")
# the same game twice (several sources): keep the better source record
setorder(g,wp,bp,year,result,ply,dedup); g <- unique(g,by=c("wp","bp","year","result","ply")); g <- unique(g,by="dedup")
# probable rapid: 3+ games of a player on one date in one event, leagues apart (as in R/mq_panel_twic.R)
league <- "TCh|4NCL|liga|league|bundes|nat(ional)? ?[0-9ab]|division|div[ .]?[0-9]|season|20[0-9]{2}-[0-9]{2}\\b"
o <- g[!is.na(dt)&!grepl(league,event,ignore.case=TRUE)&!grepl("-01-01$",dt)]
d <- rbind(o[,.(event,date,p=wp)],o[,.(event,date,p=bp)])[,.N,by=.(event,date,p)][N>=3]
rap <- unique(c(o[d,on=.(event,date,wp=p),dedup,nomatch=NULL],o[d,on=.(event,date,bp=p),dedup,nomatch=NULL])); g <- g[!dedup%in%rap]; cat("probable rapid out:",length(rap),"\n")
# already in TWIC (June 2012 on)
t <- as.data.table(read_parquet(file.path(R,"data/twic_games.parquet"),col_select=c("date","white_fide_id","black_fide_id","result")))[date>=as.IDate("2012-05-01")&date<as.IDate("2015-02-01")]
t[,`:=`(wp=as.character(white_fide_id),bp=as.character(black_fide_id))]
l <- g[year>=2012]; m <- merge(l[,.(dedup,wp,bp,result,dt,year)],t[,.(wp,bp,result,td=date)],by=c("wp","bp","result"),allow.cartesian=TRUE)
m <- m[(is.na(dt)&year(td)==year)|abs(as.integer(dt-td))<=30]; g <- g[!dedup%in%m$dedup]; cat("already in TWIC:",uniqueN(m$dedup),"\n")
g <- g[(year-wb)%between%c(25,95)|(year-bb)%between%c(25,95)]
cat("eligible, with a player of 25+:",nrow(g),"\n"); print(g[,.(n=.N,by_name=mean(wlink=="name"|blink=="name")),keyby=year])
set.seed(20261229); g[,r:=sample(.N),by=year]; g <- g[r<=per_year]; g[,z:=runif(.N)]; setorder(g,r,z); g[,order:=.I]
g[,period:=fcase(year<2000,"1990-1999",year<2005,"2000-2004",year<2010,"2005-2009",default="2010-2014")]
g[,game_id:=paste0("L",dedup)]
s <- g[,.(order,game_id,year,date,event,site,round,white,black,result,ply,source,period,white_player=wp,black_player=bp,white_elo=welo,black_elo=belo,white_birth_year=wb,black_birth_year=bb,white_sex=wsex,black_sex=bsex,white_fed=wfed,black_fed=bfed,white_link=wlink,black_link=blink)]
fwrite(s,file.path(out,"sample.csv.gz")); for(p in unique(g$period)) fwrite(g[period==p,.(dedup,order)],file.path(out,paste0("id_",p,".txt")),sep="\t",col.names=FALSE)
b <- rbind(s[,.(age=year-white_birth_year,p=white_player)],s[,.(age=year-black_birth_year,p=black_player)])[age%between%c(25,95)]
cat("drawn:",nrow(s),"\n"); print(b[,.(player_games=.N,players=uniqueN(p)),keyby=.(band=cut(age,c(25,40,50,60,70,96),right=FALSE))])
