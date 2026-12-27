#include "join-cache.inc"
 for(unsigned ix=0,limit=prequalified?prequalified->size():it->second.size();ix<limit;++ix){const auto& group=it->second[prequalified?(*prequalified)[ix]:ix];
  if(closed[group.number]<=row)continue;
  const unsigned j=group.site,k=r.length-1-j;
  if(!prequalified and job.canonical and ((j<20&&((r.k1>>(2*(19-j)))&3)!=group.code)||(k<20&&((r.k2>>(2*(19-k)))&3)!=3-group.code)))continue;
  bool eligible=false,examined=false;
  uint64_t latest=0;
  for(unsigned i:group.queries){
   uint64_t prev=best[i].load(memory_order_relaxed);
   if(prev>row){
    if(!read){x=get(a,r.raw1);y=get(b,r.raw2);require(pair_id(x.id)==pair_id(y.id));read=true;}
    if(!examined){eligible=j<x.seq.size()&&k<y.seq.size()&&x.seq[j]=="ACGT"[group.code]&&y.seq[k]=="TGCA"[group.code]&&x.qual[j]>=53&&y.qual[k]>=53;examined=true;}
    if(eligible&&pair_id(x.id)!=pair_id(qs[i].id)){
     while(prev>row&&!best[i].compare_exchange_weak(prev,row,memory_order_relaxed)){}
     if(prev>row){found[w].push_back({row,i,string(x.id)});prev=row;}
    }
   }
   latest=max(latest,prev);
  }
  closed[group.number]=latest;
 }
 });}
