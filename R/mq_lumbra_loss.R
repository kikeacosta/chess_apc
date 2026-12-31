# Loss per player and game for both sources, with the common opening filter of py/mq_lumbra_theory.py and the scoring
# function of R/mq_panel_loss.R. Usage: Rscript R/mq_lumbra_loss.R ROOT lumbra|twic|lumbra15 [workers=3] [FOLDER=move_quality_lumbra]
# Writes data/FOLDER/loss_<source>.csv.gz. FOLDER = move_quality_lumbra_2015 also has the Lumbra games of 2015-2025 (lumbra15)
suppressPackageStartupMessages({library(data.table);library(parallel)})
a <- commandArgs(TRUE); root <- a[1]; src <- a[2]; w <- if(length(a)>2) as.integer(a[3]) else 3L
for(e in parse("R/mq_panel_loss.R")) if(is.call(e)&&identical(e[[1]],as.name("<-"))&&identical(e[[2]],as.name("score_batch"))) eval(e)
L <- file.path(root,"data",if(length(a)>3) a[4] else "move_quality_lumbra"); D <- file.path(root,"data",c(lumbra="move_quality_lumbra",lumbra15="move_quality_lumbra_2015",twic="move_quality_panel")[[src]])
th <- file.path(L,"theory",src); f <- file.path(D,"evals_1000_back",list.files(file.path(th,"moves")))
cl <- makeCluster(w); d <- rbindlist(parLapplyLB(cl,f,score_batch,by_game=TRUE,dir=th,chunk.size=10)); stopCluster(cl)
s <- if(src!="twic") fread(file.path(D,"sample.csv.gz"),colClasses=list(character=c("game_id","white_player","black_player")))[,.(game_id,order,year,date,source,wid=white_player,bid=black_player,white_elo,black_elo,white_birth_year,black_birth_year,wl=white_link,bl=black_link)] else
  rbindlist(lapply(c("sample.csv.gz","extension.csv.gz"),function(x) fread(file.path(D,x),select=c("game_id","order","year","date","white_fide_id","black_fide_id","white_elo","black_elo","white_birth_year","black_birth_year"))))[,.(game_id=as.character(game_id),order,year,date=as.character(date),source="TWIC",wid=as.character(white_fide_id),bid=as.character(black_fide_id),white_elo,black_elo,white_birth_year,black_birth_year,wl="id",bl="id")]
d[,game_id:=as.character(game_id)]
side <- function(me,op,w,i,j,l) s[,.(game_id,order,year,date,source,white=w,id=get(i),link=get(l),elo=get(paste0(me,"_elo")),age=year-get(paste0(me,"_birth_year")),opp_id=get(j),opp_elo=get(paste0(op,"_elo")),opp_age=year-get(paste0(op,"_birth_year")))]
d <- merge(rbind(side("white","black",TRUE,"wid","bid","wl"),side("black","white",FALSE,"bid","wid","bl")),d,by=c("game_id","white"))
d <- merge(d,d[moves>=10,.(game_id,white=!white,opp_loss=loss)],by=c("game_id","white"),all.x=TRUE)
fwrite(d,file.path(L,paste0("loss_",src,".csv.gz")))
k <- d[moves>=10&!is.na(opp_loss)]
cat(src,": games",uniqueN(d$game_id)," with 10+ moves on both sides",round(100*nrow(k)/nrow(d)),"% ; mean moves",round(mean(k$moves),1),"of",round(mean(k$moves_all),1),"; loss",round(mean(k$loss),3),"; best",round(mean(k$best),3),"; serious",round(mean(k$serious),4),"\n")
