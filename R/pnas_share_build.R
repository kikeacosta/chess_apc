# Our TWIC games scored with the measure of Strittmatter, Sunde & Zegners (2020, PNAS): share of optimal moves.
#
# Usage: Rscript R/pnas_share_build.R [root=.] [workers=6] [batches=all]
# Reads  data/move_quality_panel/evals_1000_back/batch_*.csv.gz (py/mq_panel_eval.py), sample.csv.gz, extension.csv.gz
# Writes data/move_quality_panel/share_pnas.csv.gz, one row per player and game, every move 10-100 (theory and decided
#        positions included, as in their data):
#   opt    % of moves after which the evaluation is not worse than before: their definition
#   best   % of moves equal to the engine's choice
#   n      moves scored;  nmove  number of the last one (their games have 20 or more)
suppressPackageStartupMessages({library(data.table);library(parallel)})
a <- commandArgs(TRUE); root <- if(length(a)) a[1] else "."; workers <- if(length(a)>1) as.integer(a[2]) else 6L
dir <- file.path(root,"data/move_quality_panel")
score <- function(f) {
  library(data.table); setDTthreads(1); z <- gzfile(f); x <- fread(text=readLines(z),colClasses=list(character=c("evals","best"))); close(z)
  v <- strsplit(x$evals," ",fixed=TRUE); n <- lengths(v)
  d <- data.table(game_id=rep(x$game_id,n),ply=rep(x$first_ply,n)+sequence(n)-1L,v=unlist(v),hit=unlist(strsplit(x$best," ",fixed=TRUE))=="=")
  d[,e:=suppressWarnings(as.numeric(v))]                                    # centipawns, White's side
  d[startsWith(v,"#"),e:=fifelse(startsWith(v,"#-"),-1e5,1e5)]
  d[v=="1-0",e:=1e5]; d[v=="0-1",e:=-1e5]; d[v=="1/2-1/2",e:=0]
  d[,e2:=shift(e,-1L),by=game_id]; d <- d[!is.na(e2)&ply<=199L][,white:=ply%%2L==0L][,ok:=fifelse(white,e2>=e,e2<=e)]
  d[,.(n=.N,opt=100*mean(ok),best=100*mean(hit),nmove=max(ply)%/%2L+1L),by=.(game_id,white)]
}
f <- list.files(file.path(dir,"evals_1000_back"),"^batch_.*\\.csv\\.gz$",full.names=TRUE); pilot <- length(a)>2; if(pilot) f <- f[round(seq(1,length(f),length.out=as.integer(a[3])))]
cl <- makeCluster(workers); d <- rbindlist(parLapplyLB(cl,f,score,chunk.size=10)); stopCluster(cl)
k <- c("game_id","year","date","white_fide_id","black_fide_id","white_elo","black_elo","white_birth_year","black_birth_year")
s <- unique(rbindlist(lapply(c("sample.csv.gz","extension.csv.gz"),function(x) fread(file.path(dir,x),select=k))),by="game_id")
d <- merge(d,s,by="game_id"); w <- d$white
d[,`:=`(id=fifelse(w,white_fide_id,black_fide_id),elo=fifelse(w,white_elo,black_elo),opp_elo=fifelse(w,black_elo,white_elo),age=year-fifelse(w,white_birth_year,black_birth_year))]
d <- d[,.(game_id,white,year,date,id,elo,opp_elo,age,n,nmove,opt=round(opt,3),best=round(best,3))]
if(!pilot) fwrite(d,file.path(dir,"share_pnas.csv.gz"))
cat(uniqueN(d$game_id),"games,",nrow(d),"player-games; mean opt",round(mean(d$opt),1),"best",round(mean(d$best),1),"moves",round(mean(d$n),1),"\n")
if(pilot) {o <- fread(cmd=NULL,file=file.path(dir,"loss_1000_back.csv.gz"),select=c("game_id","white","moves","moves_all","best")); m <- merge(d,o,by=c("game_id","white")); cat("correlation with our share of best moves (undecided, out of theory):",round(cor(m$best.x,m$best.y,use="complete.obs"),2),"\n")}
