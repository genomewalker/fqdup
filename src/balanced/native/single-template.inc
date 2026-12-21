bool same_template_ends(const Record& focal,const Record& donor){
 if(focal.seq.size()!=donor.seq.size()||focal.seq.size()<64)return false;
 array<unsigned,4> good{},letters{};
 unsigned low_disagreements=0;
 for(size_t p=0;p<focal.seq.size();++p){
  unsigned bin=4*p/focal.seq.size();
  auto a=View("ACGT").find(focal.seq[p]),b=View("ACGT").find(donor.seq[p]);
  if(a==View::npos||b==View::npos)return false;
  if(a!=b){
   if(min(focal.qual[p],donor.qual[p])>=53||++low_disagreements>8)return false;
   continue;
  }
  if(min(focal.qual[p],donor.qual[p])>=58){++good[bin];letters[bin]|=1u<<a;}
 }
 for(unsigned i=0;i<4;++i)if(good[i]<12||__builtin_popcount(letters[i])<3)return false;
 return true;
}
void template_set_vote(string& output,const Record& focal,const Record& other,int mate,size_t length,const array<vector<SavedDonor>,2>& evidence){
 const auto& same=evidence[mate-1];const auto& opposite=evidence[2-mate];size_t count=same.size();
 if(length<64||count==0)return;
 vector<size_t> pool;
 for(size_t h=0;h<count;++h){
  const auto& d=same[h].rec;const auto& e=opposite[h].rec;
  if(d.id!=e.id||d.id==focal.id)fail("unexpected template evidence");
  if(same_template_ends(other,e)&&same_template_ends(focal,d))pool.push_back(h);
 }
 if(pool.empty())return;
 auto edge_vote=[&](size_t p){
  if(output[p]!=focal.seq[p]||focal.qual[p]>52||pool.size()<2)return;
  auto lo=min(p<20?size_t(0):p-20,length-41);
  unsigned votes=0;char allele=0;
  for(size_t h:pool){
   const auto& d=same[h].rec;if(d.qual[p]<63)continue;
   if(d.seq[p]==focal.seq[p]||(allele&&d.seq[p]!=allele))return;
   allele=d.seq[p];if(d.qual[p]<68)continue;
   unsigned matches=0;bool exact=true;
   for(size_t j=lo;j<lo+41;++j)if(j!=p){
    if(d.seq[j]!=focal.seq[j]){exact=false;break;}matches+=min(d.qual[j],focal.qual[j])>=53;
   }
   if(exact&&matches>=24)++votes;
  }
  if(votes<2)return;
  if(p<25&&((focal.seq[p]=='T'&&allele=='C')||(focal.seq[p]=='A'&&allele=='G')))return;
  output[p]=allele;
 };
 for(size_t p=0;p<25;++p)edge_vote(p);
 for(size_t p=length-25;p<length;++p)edge_vote(p);
 for(size_t p=25;p+25<length;++p){
  if(output[p]!=focal.seq[p]||focal.qual[p]<43||focal.qual[p]>52)continue;
  char allele=0;bool veto=false,credible=false;
  for(size_t h:pool){
   const auto& d=same[h].rec;
   if(d.qual[p]<63)continue;
   if(d.seq[p]==focal.seq[p]||(allele&&d.seq[p]!=allele)){veto=true;break;}
   allele=d.seq[p];if(d.qual[p]<68||credible)continue;
   unsigned left=0,right=0;bool discord=false;
   for(size_t j=p-12;j<=p+12;++j){
    if(j==p)continue;
    if(d.seq[j]!=focal.seq[j]){discord=true;break;}
    if(min(focal.qual[j],d.qual[j])>=53)(j<p?left:right)++;
   }
   if(!discord&&left>=8&&right>=8)credible=true;
  }
  if(!veto&&credible)output[p]=allele;
 }
}
