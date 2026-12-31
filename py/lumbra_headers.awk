# One tab-separated line per game, from the header tags only
BEGIN{ n=split("Event Site Date Round White Black Result PlyCount WhiteElo BlackElo WhiteFideId BlackFideId Source IdentityEvidenceWhite IdentityEvidenceBlack TimeControl DeduplicatorId",K," "); for(i=1;i<=n;i++){want[K[i]]=1; h=h (i>1?"\t":"") K[i]}; print h }
function out(  i,s){ if(!have) return; s=""; for(i=1;i<=n;i++) s=s (i>1?"\t":"") V[K[i]]; print s; delete V; have=0 }
/^\[/{ p=index($0," "); k=substr($0,2,p-2); if(k=="Event") out(); if(k in want){ v=substr($0,p+2); sub(/"\][ \r]*$/,"",v); gsub(/[\t"]/," ",v); V[k]=v; have=1 } }
END{ out() }
