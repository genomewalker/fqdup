#include "single-template.inc"
struct DelayedFamily {
 struct Block {EvidenceBlock evidence;array<size_t,5> bytes;};
 deque<Block> pending;
 deque<shared_ptr<const FamilyBatch>> history;
 const int* input_fd;
 explicit DelayedFamily(const int* fd):input_fd(fd){}
 void consume(DuplexEpoch& epochs){
  auto& ev=pending.front().evidence;
  Tables tables;
  for(const auto& b:history)tables[b->order%tables.size()]=b;
  auto current=ev.family;
  tables[current->order%tables.size()]=current;
  for(size_t j=1;j<pending.size();++j)tables.future.at(j-1)=pending[j].evidence.family;
  array<DonorLocation,32> refs;
  array<vector<SavedDonor>,2> focal,donors;
  size_t cached=chunk,count=0;bool newer=false,ready=false;
  for(const auto& query:ev.deferred){
   if(cached!=query.index){
    cached=query.index;newer=false;ready=false;
    const auto& row=current->rows[cached];
    count=dual_anchor_donors(tables,current->order*chunk+cached,row,refs,true,&newer);
    if(count&&count<=refs.size()){
     auto loc=current->location(row);
     for(int m=0;m<2;++m)if(!load_family(focal[m],1,&loc,m+1,input_fd[m],View{}))fail("delayed focal read");
     ready=load_family(donors[0],count,refs.data(),1,input_fd[0],focal[0][0].rec.id)
         &&load_family(donors[1],count,refs.data(),2,input_fd[1],focal[1][0].rec.id);
    }
   }
   if(!ready)continue;
   const Record& src=focal[query.mate-1][0].rec;
   const Record& other=focal[2-query.mate][0].rec;string selector(src.seq.size(),'N');
   auto ix=query.first_exclusion;
   const auto stop=ix+query.exclusions;
   const auto first=ev.excluded.begin()+ix,last=ev.excluded.begin()+stop;
   ix=lower_bound(first,last,25)-ev.excluded.begin();
   for(size_t pos=25;pos+25<query.length;++pos){
    if(ix<stop&&ev.excluded[ix]==pos){++ix;continue;}
    if(src.qual[pos]>=43&&src.qual[pos]<=62&&View("ACGT").find(src.seq[pos])!=View::npos)selector[pos]=src.seq[pos];
   }
   if(newer&&count>1)distant_mate_vote(selector,0,src,other,query.mate,query.length,input_fd,refs.data(),count,true,&donors);
   if(query.length>=64 && count>=2){
    auto fill_edge=[&](size_t p){
     if(src.qual[p]<=52 && View("ACGT").find(src.seq[p])!=View::npos && !binary_search(first,last,p))selector[p]=src.seq[p];
    };
    for(size_t p=0;p<25;++p)fill_edge(p);
    for(size_t p=query.length-25;p<query.length;++p)fill_edge(p);
   }
   template_set_vote(selector,src,other,query.mate,query.length,donors);
   for(size_t pos=0;pos<query.length;++pos)if(selector[pos]!='N'&&selector[pos]!=src.seq[pos]){
    size_t start=min(pos<12?size_t(0):pos-12,size_t(query.length-25));
    auto word=string(src.seq.substr(start,25));if(word.find_first_not_of("ACGT")!=string::npos)continue;
    Ticket t{hash<View>{}(src.id),query.offset+pos,{word,word}};
    if(query.merged_length && pos>=size_t(query.length-query.merged_overlap))continue;
    if(query.merged_length){t.write_merged=true;t.member_wing=query.merged_length>other.seq.size()&&pos<query.merged_length-other.seq.size();t.offset=query.offset+(query.mate==1?pos:query.merged_length-1-pos);}
    t.slot=query.mate+1;t.read_start=start;t.called_index=pos-start;t.allele[1][t.called_index]=selector[pos];
    t.evidence.flags=2;t.required_bit=2;ev.tickets.push_back(move(t));
   }
  }
  history.push_back(move(ev.family));if(history.size()>Tables::lookahead)history.pop_front();
  vector<uint16_t>().swap(ev.excluded);vector<DeferredMate>().swap(ev.deferred);epochs.accept(move(ev),pending.front().bytes);pending.pop_front();
 }
 void put(EvidenceBlock&& block,const array<size_t,5>& bytes,DuplexEpoch& epochs){
  pending.push_back({move(block),bytes});if(pending.size()>Tables::lookahead)consume(epochs);
 }
 void finish(DuplexEpoch& epochs){while(!pending.empty())consume(epochs);}
};
