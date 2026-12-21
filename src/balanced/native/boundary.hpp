int physical_end(View x,View q,View y,View r,View adapter1,View adapter2,size_t keep1,size_t keep2){
 constexpr View dna="ACGT",rc="TGCA";
 const size_t limit=min(x.size(),y.size());
 if(limit<34||limit>512||max(keep1,keep2)<=32)return -1;
 array<uint64_t,9> seeds{};
 auto mark=[&](size_t n){seeds[n/64]|=1ULL<<(n%64);};
 auto propose=[&](View s,View a){
  for(size_t p=0;p+6<=min(size_t(24),a.size());p+=6){
   auto tile=a.substr(p,6);
   const size_t max_n=min({limit-2,max(keep1,keep2)-1,s.size()-p-6});
   size_t n=32;
   const auto first=_mm256_set1_epi8(tile[0]),last=_mm256_set1_epi8(tile[5]);
   for(;n+31<=max_n;n+=32){
    const char* text=s.data()+n+p;
    auto lo=_mm256_cmpeq_epi8(first,_mm256_loadu_si256(reinterpret_cast<const __m256i*>(text)));
    auto hi=_mm256_cmpeq_epi8(last,_mm256_loadu_si256(reinterpret_cast<const __m256i*>(text+5)));
    uint32_t bits=static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_and_si256(lo,hi)));
    while(bits){auto off=__builtin_ctz(bits);bits&=bits-1;if(!memcmp(text+off+1,tile.data()+1,4))mark(n+off);}
   }
   for(;n<=max_n;++n)if(s[n+p]==tile[0]&&!memcmp(s.data()+n+p+1,tile.data()+1,5))mark(n);

  }
 };
 propose(x,adapter1);propose(y,adapter2);
 for(size_t overlap=2;overlap<6;++overlap)mark(limit-overlap);
 int strict=-1,loose=-1;
 for(size_t bucket=0;bucket<=limit/64;++bucket)for(uint64_t bits=seeds[bucket];bits;bits&=bits-1){
  size_t n=bucket*64+__builtin_ctzll(bits);if(n<32||n+2>limit||n>=max(keep1,keep2))continue;
  // Both decision paths reject two jointly Q25+ disagreements anywhere.
  // Test 32 positions before doing the adapter vote or the full alignment.
  auto yy=reverse_bytes(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(y.data()+n-32)));
  auto qq=reverse_bytes(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(r.data()+n-32)));
  auto xx=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(x.data()));
  auto qx=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(q.data()));
  auto high=_mm256_cmpgt_epi8(_mm256_min_epi8(qx,qq),_mm256_set1_epi8(57));
  const auto valid_bases=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'A',0,'C','T',0,0,'G',0,0,0,0,0,0,0,0));
  const auto comp=_mm256_broadcastsi128_si256(_mm_setr_epi8(0,'T',0,'G','A',0,0,'C',0,0,0,0,0,0,0,0));
  auto idx=_mm256_and_si256(yy,_mm256_set1_epi8(15));
  auto valid=_mm256_and_si256(_mm256_cmpeq_epi8(yy,_mm256_shuffle_epi8(valid_bases,idx)),_mm256_cmpgt_epi8(yy,_mm256_setzero_si256()));
  auto ok=_mm256_and_si256(valid,_mm256_cmpeq_epi8(xx,_mm256_shuffle_epi8(comp,idx)));
  unsigned bad=_mm256_movemask_epi8(_mm256_andnot_si256(ok,high));
  if(bad&(bad-1))continue;
  unsigned exact_short=0,long_clean=0,total_good=0,disagree=0,with_hits=0;
  bool short_bad=false;
  for(unsigned mate=0;mate<2;++mate){
   View s=mate?y:x,quality=mate?r:q,a=mate?adapter2:adapter1;
   size_t width=min({s.size()-n,a.size(),size_t(24)});
   unsigned good=0,bad=0;
   for(size_t j=0;j<width;++j)if(quality[n+j]>=53){
    s[n+j]==a[j]?++good:++bad;
   }
   if(width<6){if(s.substr(n,width)!=a.substr(0,width))short_bad=true;else exact_short+=width;}
   long_clean+=width>=10&&s.substr(n,10)==a.substr(0,10)&&good>=7;
   with_hits+=good>=3;total_good+=good;disagree+=bad;
  }
  bool strict_adapter=!short_bad&&disagree<=2&&(long_clean||(with_hits==2&&total_good>=8)||(exact_short>=4&&total_good>=3));
  bool loose_adapter=disagree<=2&&(long_clean||total_good>=3||exact_short>=2);
  if(!strict_adapter&&!loose_adapter)continue;
  unsigned third[3]{},bases[3]{},strong=0,conflicts=0;
  for(size_t i=0;i<n;++i){
   size_t j=n-1-i;if(min(q[i],r[j])<53)continue;
   auto z=dna.find(y[j]);if(z==View::npos||x[i]!=rc[z]){if(min(q[i],r[j])>=58)++conflicts;continue;}
   unsigned t=(3*i)/n;++third[t];bases[t]|=1u<<z;++strong;
  }
  if(strict_adapter&&strong>=24&&!conflicts&&third[0]>=6&&third[2]>=6&&__builtin_popcount(bases[0])>=3&&__builtin_popcount(bases[2])>=3)strict=strict==-1?int(n):-2;
  if(loose_adapter&&loose!=-2){
   unsigned sectors=0;for(unsigned t=0;t<3;++t)sectors+=third[t]>=8&&__builtin_popcount(bases[t])>=3;
   if(strong<48||sectors<2||conflicts>1||50*conflicts>strong)continue;
   bool competing=false;
   for(size_t alt=24;alt+24<=x.size()+y.size()&&!competing;++alt){
    if(alt==n)continue;
    unsigned right=0,wrong=0;
    const size_t a=alt>y.size()?alt-y.size():0,stop=min(x.size(),alt);
    for(size_t i=a;i<stop;++i){
     size_t j=alt-1-i;if(min(q[i],r[j])<53)continue;
     auto z=dna.find(y[j]);if(z!=View::npos&&x[i]==rc[z])++right;
     else if(min(q[i],r[j])>=58 && ++wrong>2)break;
    }
    competing=right>=24&&wrong<=2&&40*wrong<=right;
   }
   if(!competing)loose=loose==-1?int(n):-2;
  }
 }
 return strict>=0?strict:(loose>=0?loose:-1);
}
void trim_physical_mates(const Record& x,const Record& y,View adapter2,array<string,5>& data,const size_t (&previous)[3]){
 size_t start[2],length[2];
 for(unsigned i=0;i<2;++i){
  auto& out=data[i+2];start[i]=out.find('\n',previous[i+1])+1;length[i]=out.find('\n',start[i])-start[i];
 }
 int end=physical_end(x.seq,x.qual,y.seq,y.qual,"AGATCGGAAGAGCACACGTCTGAACTCCAG",adapter2,length[0],length[1]);
 if(end<0)return;
 for(unsigned i=0;i<2;++i){
  auto& out=data[i+2];if(length[i]<=size_t(end))continue;
  const auto& r=i?y:x;
  string seq=out.substr(start[i],end),qual=out.substr(start[i]+length[i]+3,end);
  out.resize(previous[i+1]);out+=r.header;out+=" FQT=v1;ch=";out+=i?"r2;m=2":"r1;m=1";out+=";olen=";out+=to_string(r.seq.size());out+=";s=0;e=";out+=to_string(end);out+='\n';out+=seq;out+="\n+\n";out+=qual;out+='\n';
 }
}
