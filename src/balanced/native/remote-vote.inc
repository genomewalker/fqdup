void distant_mate_vote(string& output,size_t start,const Record& focal,const Record& other,
                       int mate,size_t len,const int* fd,const DonorLocation* refs,size_t count,bool extended_band=false,
                       const array<vector<SavedDonor>,2>* loaded=nullptr){
 if(count<2||len<25||other.seq.size()<64)return;
 auto eligible=[&](size_t p){return focal.qual[p]>=43&&focal.qual[p]<=(extended_band?62:52) &&
   output[start+p]==focal.seq[p] && View("ACGT").find(focal.seq[p])!=View::npos;};
 size_t first=12;while(first+12<len&&!eligible(first))++first;
 if(first+12>=len)return;
 array<vector<SavedDonor>,2> local;
 if(!loaded){
  if(!load_family(local[mate-1],count,refs,mate,fd[mate-1],focal.id) ||
     !load_family(local[2-mate],count,refs,3-mate,fd[2-mate],focal.id))return;
  loaded=&local;
 }
 const auto& same=(*loaded)[mate-1];const auto& opposite=(*loaded)[2-mate];
 vector<size_t> pool;
 for(size_t h=0;h<count;++h){
  auto& r=opposite[h].rec;
  if(r.id!=same[h].rec.id)fail("family vote pair mismatch");
  if(r.seq.size()!=other.seq.size())continue;
  unsigned left=0,right=0;bool inconsistent=false;
  for(size_t j=16;j<64;++j){
   if(std::min(other.qual[j],r.qual[j])<53)continue;
   if(other.seq[j]!=r.seq[j]||View("ACGT").find(r.seq[j])==View::npos){inconsistent=true;break;}
   if(j<40)++left;else ++right;
  }
  if(!inconsistent&&left>=8&&right>=8)pool.push_back(h);
 }
 if(pool.size()<2)return;
 for(size_t p=first;p+12<len;++p){
  if(!eligible(p))continue;
  unsigned votes=0;char allele=0;bool veto=false;
  for(size_t h:pool){
   const auto& d=same[h].rec;if(d.seq.size()<=p+12||d.qual[p]<63)continue;
   unsigned mismatches=0;
   for(size_t j=p-12;j<=p+12;++j){
    if(j==p)continue;
    if(View("ACGT").find(d.seq[j])==View::npos||View("ACGT").find(focal.seq[j])==View::npos){mismatches=3;break;}
    if(d.seq[j]==focal.seq[j])continue;
    if(std::min(d.qual[j],focal.qual[j])>=53||++mismatches>2){mismatches=3;break;}
   }
   if(mismatches>2)continue;
   char b=d.seq[p];if(b==focal.seq[p]||(allele&&allele!=b)||View("ACGT").find(b)==View::npos){veto=true;break;}
   allele=b;++votes;
  }
  if(veto||votes<2)continue;
  if(focal.qual[p]>=53){
   // Higher-quality focal calls require three Q35 votes, a long local match,
   // and the independent opposite-mate checks already enforced on every voter.
   if(votes<3||p<25||p+25>=len)continue;
   unsigned reliable=0;
   for(size_t h:pool){
    const auto& d=same[h].rec;
    if(p+20>=d.seq.size()||d.qual[p]<68||d.seq[p]!=allele)continue;
    unsigned conflicts=0;
    for(size_t j=p-20;j<=p+20;++j)if(j!=p){
     if(View("ACGT").find(focal.seq[j])==View::npos||View("ACGT").find(d.seq[j])==View::npos){conflicts=3;break;}
     if(d.seq[j]!=focal.seq[j]&&(min(d.qual[j],focal.qual[j])>=53||++conflicts>2)){conflicts=3;break;}
    }
    reliable+=conflicts<=2;
   }
   if(reliable<3)continue;
  }
  if(votes==2){
   if(p<20||p+20>=len)continue;
   unsigned extended=0;
   for(size_t h:pool){
    const auto& d=same[h].rec;if(p+20>=d.seq.size()||d.qual[p]<68||d.seq[p]!=allele)continue;
    unsigned mismatches=0;
    for(size_t j=p-20;j<=p+20;++j){
     if(j==p)continue;
     if(View("ACGT").find(d.seq[j])==View::npos||View("ACGT").find(focal.seq[j])==View::npos){mismatches=3;break;}
     if(d.seq[j]!=focal.seq[j]&&(std::min(d.qual[j],focal.qual[j])>=53||++mismatches>2)){mismatches=3;break;}
    }
    extended+=mismatches<=2;
   }
   if(extended!=2)continue;
  }
  if((p<25||p+25>=len)&&((focal.seq[p]=='T'&&allele=='C')||(focal.seq[p]=='A'&&allele=='G')))continue;
  output[start+p]=allele;
 }
}
