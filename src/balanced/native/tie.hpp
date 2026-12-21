struct TieRow {uint32_t seq,length,word;};
struct TieSite {uint32_t row,pos;uint8_t bases,phred;};
struct TieOverride {uint32_t row,pos;char observed;};
struct TieChunk {
 vector<TieRow> rows;
 vector<TieSite> sites;
 vector<uint32_t> mask;
 vector<TieOverride> overrides;
 void capture(const Record& x,const Record& y,const string& merged,size_t header,bool agreed){
  size_t seq=merged.find('\n',header)+1,end=merged.find('\n',seq);
  if(!seq||end==string::npos||end>UINT32_MAX)fail("tie record span");
  const auto n=uint32_t(end-seq),row=uint32_t(rows.size()),word=uint32_t(mask.size());
  rows.push_back({uint32_t(seq),n,word});mask.resize(word+(uint64_t(n)+31)/32,0);
  unsigned lo=n>y.seq.size()?n-y.seq.size():0,hi=min(size_t(n),x.seq.size());if(lo>=hi)return;
  auto scalar=[&](unsigned i){unsigned j=n-1-i;char l=x.seq[i],raw=y.seq[j];
   auto a=View("ACGT").find(l),b=View("TGCA").find(raw);if(a>=4||b>=4)return;
   if(a==b){if(min(x.qual[i],y.qual[j])<53)return;
    mask[word+i/32]|=uint32_t(1)<<(i%32);if(l!=merged[seq+i])overrides.push_back({row,i,l});}
   else if(x.qual[i]==y.qual[j])sites.push_back({row,i,uint8_t(a|(b<<2)),uint8_t(x.qual[i]-33)});};
  unsigned i=lo;for(;i<hi&&i%32;++i)scalar(i);
  const auto table=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'T',0,'G','A',0,0,'C',0,0,0,0,0,0,0,0));
  const auto canonical=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'A',0,'C','T',0,0,'G',0,0,0,0,0,0,0,0));
  for(;i+32<=hi;i+=32){
   const auto l=_mm256_loadu_si256((const __m256i*)(x.seq.data()+i));
   const auto lv=_mm256_loadu_si256((const __m256i*)(x.qual.data()+i));
   const auto rv=reverse_bytes(_mm256_loadu_si256((const __m256i*)(y.qual.data()+n-i-32)));
   auto eligible=_mm256_cmpgt_epi8(_mm256_min_epu8(lv,rv),_mm256_set1_epi8(52));
   if(!agreed){
    const auto r=reverse_bytes(_mm256_loadu_si256((const __m256i*)(y.seq.data()+n-i-32)));
    auto idx=_mm256_and_si256(r,_mm256_set1_epi8(15));auto rc=_mm256_shuffle_epi8(table,idx);
    auto valid=_mm256_and_si256(_mm256_cmpeq_epi8(r,_mm256_shuffle_epi8(canonical,idx)),_mm256_cmpgt_epi8(rc,_mm256_setzero_si256()));
    const auto same=_mm256_cmpeq_epi8(l,rc);eligible=_mm256_and_si256(eligible,_mm256_and_si256(valid,same));
    unsigned ties=_mm256_movemask_epi8(_mm256_andnot_si256(same,_mm256_and_si256(valid,_mm256_cmpeq_epi8(lv,rv))));
    while(ties){scalar(i+__builtin_ctz(ties));ties&=ties-1;}
   }
   unsigned yes=_mm256_movemask_epi8(eligible);mask[word+i/32]=yes;
   auto c=_mm256_loadu_si256((const __m256i*)(merged.data()+seq+i));
   unsigned dif=yes&~unsigned(_mm256_movemask_epi8(_mm256_cmpeq_epi8(l,c)));
   while(dif){auto k=i+__builtin_ctz(dif);overrides.push_back({row,k,x.seq[k]});dif&=dif-1;}
  }
  for(;i<hi;++i)scalar(i);
 }
};
class TieInference {
 struct Block {uint64_t output,rows,words;uint32_t word_count,output_size,n;vector<TieOverride> overrides;};
 struct Site {uint64_t ordinal,seq;uint32_t pos,len,group;uint8_t bases,phred;};
 struct Group {const string* masked;unsigned pos;array<uint32_t,4> count{};};
 struct Extra {uint32_t group,next,allele;};
 static constexpr auto absent=UINT32_MAX;
 struct Plan {uint32_t first_group,extra;unsigned allele;};
 struct Entry {uint32_t tag=0,id=absent;};
 FILE* scratch=tmpfile();FILE* masks=tmpfile();uint64_t words=0;unordered_map<uint64_t,char> prior;
 vector<Block> blocks;
 vector<Site> sites;
 uint64_t row_count=0,output_size=0;
 static void fetch(int fd,void* dest,size_t size,uint64_t offset){
  char* to=static_cast<char*>(dest);while(size){ssize_t n=pread(fd,to,size,offset);if(n<=0)fail("tie evidence read");size-=n;to+=n;offset+=n;}
 }
public:
 void original(uint64_t at,char old){prior.try_emplace(at,old);}
 TieInference(){if(!scratch||!masks)fail("tie temporary file");}
 void publish(TieChunk&& c,size_t bytes){
  if(bytes>UINT32_MAX)fail("tie chunk size");
  blocks.push_back({output_size,row_count,words,uint32_t(c.mask.size()),uint32_t(bytes),uint32_t(c.rows.size()),move(c.overrides)});words+=c.mask.size();if(fwrite(c.mask.data(),sizeof(uint32_t),c.mask.size(),masks)!=c.mask.size())fail("tie mask write");
  for(auto q:c.sites){auto& r=c.rows[q.row];sites.push_back({row_count+q.row,output_size+r.seq,q.pos,r.length,0,q.bases,q.phred});}
  if(fwrite(c.rows.data(),sizeof(TieRow),c.rows.size(),scratch)!=c.rows.size())fail("tie scratch write");
  row_count+=c.rows.size();output_size+=bytes;
 }
 void finish(const string& path,int* raw){
  if(fflush(scratch)||fflush(masks))fail("tie flush");int merged=open((path+"/merged.fq").c_str(),O_RDONLY);
  if(merged<0)fail("tie merged open");
  unordered_map<string,uint32_t> dictionary;vector<Group> groups;
  vector<Plan> plans;vector<Extra> extra;hash<View> digest;
  size_t capacity=8;while(capacity/6<sites.size())capacity*=2;
  vector<Entry> index(capacity);
  auto slot_for=[&](View seq){
   uint64_t hash=digest(seq);size_t slot=hash&(capacity-1);uint32_t tag=uint32_t(hash>>32);
   for(;;slot=(slot+1)&(capacity-1)){auto entry=index[slot];if(entry.id==absent)return slot;
    if(entry.tag!=tag)continue;const auto& pattern=plans[entry.id];auto& r=groups[pattern.first_group];
    const unsigned i=r.pos;auto& context=*r.masked;
    if(seq.size()==context.size()&&seq[i]=="ACGT"[pattern.allele]&&!seq.compare(0,i,context,0,i)&&!seq.compare(i+1,View::npos,context,i+1,View::npos))return slot;
   }};
  string seq;uint64_t cached=UINT64_MAX;
  for(auto& site:sites){if(site.seq!=cached){seq.resize(site.len);fetch(merged,seq.data(),seq.size(),site.seq);cached=site.seq;}
   char old=seq[site.pos];seq[site.pos]=0;
   auto [it,fresh]=dictionary.try_emplace(seq,groups.size());site.group=it->second;
   if(fresh){groups.push_back({&it->first,site.pos,{}});
    for(unsigned allele=0;allele<4;++allele){seq[site.pos]="ACGT"[allele];auto& entry=index[slot_for(seq)];
     if(entry.id==absent){entry={uint32_t(uint64_t(digest(seq))>>32),uint32_t(plans.size())};plans.push_back({site.group,absent,allele});}
     else{auto& plan=plans[entry.id];extra.push_back({site.group,plan.extra,allele});plan.extra=extra.size()-1;}
    }}
   seq[site.pos]=old;
  }
  vector<pair<uint64_t,char>> corrections(prior.begin(),prior.end());sort(corrections.begin(),corrections.end());
  constexpr unsigned threads=12;using Counts=array<uint32_t,4>;array<unordered_map<uint32_t,Counts>,threads> votes;
  atomic<size_t> next{0};vector<thread> workers;
  for(unsigned w=0;w<threads;++w)workers.emplace_back([&,w]{
   vector<TieRow> rows;vector<uint32_t> valid;string calls;for(;;){size_t k=next++;if(k>=blocks.size())break;const auto& b=blocks[k];if(!b.n)continue;
    rows.resize(b.n);fetch(fileno(scratch),rows.data(),b.n*sizeof(TieRow),b.rows*sizeof(TieRow));
    calls.resize(b.output_size);fetch(merged,calls.data(),calls.size(),b.output);
    valid.resize(b.word_count);fetch(fileno(masks),valid.data(),b.word_count*sizeof(uint32_t),b.words*sizeof(uint32_t));
    // First repair eligibility for sites where the initial consensus was later edited.
    auto patch=lower_bound(corrections.begin(),corrections.end(),make_pair(b.output,char(0)),[](auto x,auto y){return x.first<y.first;});
    for(;patch!=corrections.end()&&patch->first<b.output+b.output_size;++patch){
     size_t local=patch->first-b.output;
     auto it=upper_bound(rows.begin(),rows.end(),local,[](auto site,const auto& r){return site<r.seq;});
     if(it==rows.begin())continue;auto r=*--it;size_t i=local-r.seq;
     if(i<r.length&&calls[local]!=patch->second)valid[r.word+i/32]&=~(uint32_t(1)<<(i%32));
    }
    // A raw agreeing pair that differed from initial consensus has an explicit allele.
    for(const auto& e:b.overrides){auto r=rows[e.row];auto bit=uint32_t(1)<<(e.pos%32);auto& w=valid[r.word+e.pos/32];
     if(calls[r.seq+e.pos]==e.observed)w|=bit;else w&=~bit;}
    for(auto r:rows){View s(calls.data()+r.seq,r.length);auto id=index[slot_for(s)].id;if(id==absent)continue;
     const auto plan=plans[id];auto add=[&](uint32_t group,unsigned allele){auto pos=groups[group].pos;
      if(valid[r.word+pos/32]&(uint32_t(1)<<(pos%32)))++votes[w][group][allele];};
     add(plan.first_group,plan.allele);for(auto edge=plan.extra;edge!=absent;edge=extra[edge].next)add(extra[edge].group,extra[edge].allele);
    }
   }
  });
  for(auto& t:workers)t.join();for(auto& worker:votes)for(auto& [g,v]:worker)for(unsigned i=0;i<4;i++)groups[g].count[i]+=v[i];
  FILE* out=fopen((path+"/overlap.evidence").c_str(),"wbx");if(!out)fail("tie output open");
  auto varint=[&](uint64_t n){while(n>=128){fputc((n&127)|128,out);n>>=7;}fputc(int(n),out);};
  fwrite("FQTIE01\n",1,8,out);varint(row_count);varint(sites.size());uint64_t prev=0;
  for(auto& site:sites){varint(site.ordinal-prev);prev=site.ordinal;varint(site.pos);fputc(site.bases,out);fputc(site.phred,out);
   for(auto n:groups[site.group].count)varint(n);}
  if(ferror(out)||fclose(out))fail("tie output write");fclose(scratch);fclose(masks);close(merged);
 }
};
