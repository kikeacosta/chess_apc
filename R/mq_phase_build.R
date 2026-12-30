# Move quality by stretch of the game: loss and best moves of each player in moves 10-20, 21-30, 31-40, 41-60 and 61-100.
#
# Usage: Rscript R/mq_phase_build.R [root=.] [workers=6] [batches=all]
# Reads  data/move_quality_panel/evals_1000_back/batch_*.csv.gz (py/mq_panel_eval.py) and moves/ (opening theory)
# Writes data/move_quality_panel/loss_phase.csv.gz, one row per player and game. For each stretch 1 to 5, sums over the
#        moves that count in R/mq_panel_loss.R (out of theory, expected score 0.10-0.90 before the move):
#   n  moves   l  expected score lost, at most 0.20 a move   h  moves equal to the engine's   s  moves losing 0.10 or more
#   b  distance of the expected score from 0.5 before the move (how level the positions were)
suppressPackageStartupMessages({library(data.table);library(parallel)})
a <- commandArgs(TRUE); root <- if(length(a)) a[1] else "."; workers <- if(length(a)>1) as.integer(a[2]) else 6L
dir <- file.path(root,"data/move_quality_panel")
score <- function(f,dir) {
  library(data.table); setDTthreads(1); rd <- function(f,...) {z <- gzfile(f); on.exit(close(z)); fread(text=readLines(z),...)}
  x <- rd(f,colClasses=list(character=c("evals","best"))); th <- rd(file.path(dir,"moves",basename(f)),select=c("game_id","theory_ply"))
  v <- strsplit(x$evals," ",fixed=TRUE); n <- lengths(v)
  d <- data.table(game_id=rep(x$game_id,n),ply=rep(x$first_ply,n)+sequence(n)-1L,v=unlist(v),hit=unlist(strsplit(x$best," ",fixed=TRUE))=="=")
  d[,ew:=suppressWarnings(1/(1+exp(-0.00368208*as.numeric(v))))]
  d[startsWith(v,"#"),ew:=as.numeric(!startsWith(v,"#-"))]; d[v=="1-0",ew:=1]; d[v=="0-1",ew:=0]; d[v=="1/2-1/2",ew:=0.5]
  d[,ew2:=shift(ew,-1L),by=game_id]; d <- d[!is.na(ew2)&ply<=199L][,white:=ply%%2L==0L][,b:=fifelse(white,ew,1-ew)]
  d <- d[b>=0.10&b<=0.90&ply>=th$theory_ply[match(game_id,th$game_id)]][,l:=fifelse(hit,0,pmax(0,fifelse(white,ew-ew2,ew2-ew)))]
  d[,p:=findInterval(ply%/%2L+1L,c(10,21,31,41,61))]
  d <- d[,.(n=.N,l=sum(pmin(l,0.20)),h=sum(hit),s=sum(l>=0.10),b=sum(abs(b-0.5))),by=.(game_id,white,p)]
  d <- dcast(d,game_id+white~factor(p,1:5),value.var=c("n","l","h","s","b"),fill=0,sep="",drop=c(TRUE,FALSE))
  k <- grep("^[lb][1-5]$",names(d),value=TRUE); d[,(k):=lapply(.SD,round,4),.SDcols=k][]
}
f <- list.files(file.path(dir,"evals_1000_back"),"^batch_.*\\.csv\\.gz$",full.names=TRUE); pilot <- length(a)>2; if(pilot) f <- f[round(seq(1,length(f),length.out=as.integer(a[3])))]
cl <- makeCluster(workers); d <- rbindlist(parLapplyLB(cl,f,score,dir=dir,chunk.size=10)); stopCluster(cl)
if(!pilot) fwrite(d,file.path(dir,"loss_phase.csv.gz"))
o <- fread(file.path(dir,"loss_1000_back.csv.gz"),select=c("game_id","white","moves","loss","best")); m <- merge(d,o,by=c("game_id","white")); N <- m[,n1+n2+n3+n4+n5]
cat(uniqueN(d$game_id),"games,",nrow(d),"player-games. Against loss_1000_back: rows with another number of moves",sum(N!=m$moves),"; largest gap in loss",
    max(abs(100*m[,l1+l2+l3+l4+l5]/N-m$loss)),"and in best moves",max(abs(m[,h1+h2+h3+h4+h5]/N-m$best)),"\n")
print(sapply(1:5,function(j) c(moves=sum(d[[paste0("n",j)]]),with_5=sum(d[[paste0("n",j)]]>=5),loss=100*sum(d[[paste0("l",j)]])/sum(d[[paste0("n",j)]]),best=100*sum(d[[paste0("h",j)]])/sum(d[[paste0("n",j)]]),level=sum(d[[paste0("b",j)]])/sum(d[[paste0("n",j)]]))))
