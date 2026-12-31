# Link the games of Lumbra's Gigabase (over the board, 1990-2014) to the FIDE players: by the FIDE ID tag, else by
# exact name with a January rating within 100 points. Usage: Rscript R/lumbra_link.R WORK ROOT (WORK holds lumbra/*.tsv.gz
# from py/lumbra_headers.sh; writes g.parquet and u.parquet there)
suppressPackageStartupMessages({library(data.table);library(arrow);library(stringi)})
S <- commandArgs(TRUE)[1]; R <- commandArgs(TRUE)[2]; t0 <- Sys.time()
say <- function(...) cat(sprintf("\n[%.0fs] ",as.numeric(Sys.time()-t0,units="secs")),...,"\n",sep="")
g <- rbindlist(lapply(c("1990-1999","2000-2004","2005-2009","2010-2014"),function(p)
  fread(cmd=paste0("gzip -dc '",S,"/lumbra/",p,".tsv.gz'"),sep="\t",quote="",header=TRUE,colClasses="character",encoding="UTF-8",showProgress=FALSE)))
setnames(g,c("event","site","date","round","white","black","result","ply","welo","belo","wid","bid","source","wev","bev","tcraw","dedup"))
for(v in c("ply","welo","belo","wid","bid")) set(g,j=v,value=suppressWarnings(as.integer(g[[v]])))
for(v in c("welo","belo","wid","bid")) set(g,i=which(g[[v]]==0L),j=v,value=NA_integer_)
g[,year:=as.integer(substr(date,1,4))]; g <- g[year>=1990&year<=2014]
say("games read: ",nrow(g))
ev <- tolower(g$event)
g[,online:=grepl("\\bINT$",site)]
g[,std:=!online & !grepl("960|freestyle|fischer random|bullet|blitz|titled tue|speed ?chess|armageddon|rapid|rpd|\\bquick|blindfold|simul|corr|schnell|rapide|aktiv|active",ev)]
g[,res:=result%in%c("1-0","0-1","1/2-1/2")]
norm <- function(x) {x <- stri_trans_general(x,"Latin-ASCII"); x <- tolower(x); x <- gsub("[^a-z, ]"," ",x); x <- gsub(" +"," ",x); trimws(gsub(" ?, ?",",",x))}
pl <- as.data.table(read_parquet(file.path(R,"data/players.parquet"),col_select=c("player_id","fide_id","name","birth_year","first_year","last_year")))
ry <- as.data.table(read_parquet(file.path(R,"data/ratings_yearly.parquet"),col_select=c("player_id","year","rating")))
pl[,n:=norm(name)][,sur:=sub(",.*","",n)][,ini:=substr(sub("^[^,]*,?","",n),1,1)]
idm <- unique(pl[!is.na(fide_id)&player_id==as.character(fide_id)],by="fide_id")[,.(fide_id=as.integer(fide_id),player_id,birth_year)]
# distinct persons as they appear: name x year x elo x id
u <- rbind(g[,.(name=white,year,elo=welo,id=wid)],g[,.(name=black,year,elo=belo,id=bid)])
u <- u[,.N,by=.(name,year,elo,id)]; u[,k:=.I]
nm <- unique(u$name); nn <- norm(nm); u[,n:=nn[match(name,nm)]][,sur:=sub(",.*","",n)][,ini:=substr(sub("^[^,]*,?","",n),1,1)]
u[idm,on=.(id=fide_id),`:=`(pid_id=i.player_id)]
say("tag FIDE ID: ",round(100*u[!is.na(id),sum(N)]/sum(u$N),1),"% of player-games")
# candidates by surname + initial with a rating in the same or next/previous January; the Elo of the game must be near it
ry2 <- merge(ry,pl[,.(player_id,sur,ini,n)],by="player_id")
rb <- rbind(ry2[,.(sur,ini,pn=n,player_id,year,rating)],ry2[,.(sur,ini,pn=n,player_id,year=year-1L,rating)])
cand <- merge(u[!is.na(elo)&nzchar(sur)&nzchar(ini),.(k,sur,ini,un=n,year,elo)],rb,by=c("sur","ini","year"),allow.cartesian=TRUE)
cand[,d:=abs(rating-elo)]; cand <- cand[d<=100,.(d=min(d)),by=.(k,un,player_id,pn)]
cand[,ex:=un==pn]
setorder(cand,k,-ex,d)
cand[,`:=`(n=.N,nex=sum(ex),r=rowid(k)),by=k]; cand[,d2:=shift(d,-1L)]; best <- cand[r==1L,.(k,p=player_id,ex,d,nex,n,d2=fifelse(n>1L,as.numeric(d2),999))]
best <- best[(ex&nex==1)|(!ex&n==1&d<=50)|(!ex&n>1&d<=5&d2>=40)]
u[best,on="k",`:=`(pid_nm=i.p,ex=i.ex)]
chk <- u[!is.na(pid_id)&!is.na(pid_nm)]
write_parquet(g,file.path(S,"g.parquet")); write_parquet(u,file.path(S,"u.parquet")); say("cached")
