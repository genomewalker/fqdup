#pragma once
bool tolerant_ends(const Record& a,const Record& b){
 if(a.seq.size()<64||a.seq.size()!=b.seq.size())return false;
 unsigned high_diff=0,all_diff=0,matches=0,bins[4]{},diversity[4]{};
 for(size_t j=0;j<a.seq.size();++j){
  auto bp=View("ACGT").find(a.seq[j]);
  if(bp==View::npos||View("ACGT").find(b.seq[j])==View::npos)continue;
  auto q=min(a.qual[j],b.qual[j]);if(a.seq[j]!=b.seq[j]){
   if(++all_diff>12)return false;if(q>=53&&++high_diff>2)return false;
  }else if(q>=58){auto k=4*j/a.seq.size();++matches;++bins[k];diversity[k]|=1u<<bp;}
 }
 for(unsigned i=0;i<4;++i)if(bins[i]<6||__builtin_popcount(diversity[i])<2)return false;
 return matches*2>=a.seq.size();
}
void tolerant_vote(string& s,const Record& focal,const Record& other,int m,const array<vector<SavedDonor>,2>& evidence){
 vector<size_t> pool;
 for(size_t h=0;h<evidence[m].size();++h)if(tolerant_ends(focal,evidence[m][h].rec)&&tolerant_ends(other,evidence[1-m][h].rec))pool.push_back(h);
 if(pool.empty())return;
 for(size_t p=25;p+25<s.size();++p){
  if(s[p]!=focal.seq[p]||focal.qual[p]<43||focal.qual[p]>62)continue;
  unsigned votes=0;char allele=0;bool veto=false;
  for(size_t h:pool){auto& d=evidence[m][h].rec;if(d.qual[p]<58)continue;
   if(d.seq[p]==focal.seq[p]||(allele&&allele!=d.seq[p])||View("ACGT").find(d.seq[p])==View::npos){veto=true;break;}
   allele=d.seq[p];if(d.qual[p]<68)continue;
   unsigned low_diff=0,before=0,after=0;bool agree=true;
   for(size_t j=p-20;j<=p+20;++j)if(j!=p){
    auto q=min(focal.qual[j],d.qual[j]);
    if(focal.seq[j]!=d.seq[j]||View("ACGT").find(d.seq[j])==View::npos){
     if(q>=53||++low_diff>1){agree=false;break;}
    }else if(q>=53)(j<p?before:after)++;
   }
   if(agree&&before>=12&&after>=12)++votes;
  }
  if(!veto&&votes>=(focal.qual[p]<53?1u:2u))s[p]=allele;
 }
}
