// Compare all ungapped placements using the two untouched reads only.
// Leave the proposed site out of every alignment. Equal prior mass on
// overlap versus no overlap, uniform conditional prior on fragment span.
inline size_t pair_veto(const Record& x,const Record& y,size_t p){
 const size_t a=x.seq.size(),b=y.seq.size();
 if(a>255||b>255||!a||!b||p>=a||x.qual.size()!=a||y.qual.size()!=b)return false;
 constexpr View dna="ACGT",rc="TGCA";
 if(dna.find(x.seq[p])==View::npos)return false;
 static const auto reliability=[](){
  std::array<double,256> r{};
  for(int c=33;c<=126;++c)r[c]=std::max(0.,1.-(4./3.)*std::pow(10.,(33.-c)/10.));
  return r;
 }();
 double rx[256],ry[256];char yr[256];
 for(size_t i=0;i<a;++i)rx[i]=(i==p||x.seq[i]=='N')?0.:reliability[(unsigned char)x.qual[i]];
 for(size_t k=0;k<b;++k){
   auto index=dna.find(y.seq[k]);yr[k]=index==View::npos?'N':rc[index];
   ry[k]=index==View::npos?0.:reliability[(unsigned char)y.qual[k]];
 }
 double total=double(a+b-1),best=0.;size_t span=0;
 for(size_t n=1;n<a+b;++n){
  double lr=1.;
  for(size_t i=n>b?n-b:0;i<std::min(a,n);++i){
   const auto k=n-1-i;
   lr*=1.+rx[i]*ry[k]*(x.seq[i]==yr[k]?3.:-1.);
  }
  total+=lr;
  if(lr>best){best=lr;span=n;}
 }
 // Require a uniquely supported non-readthrough overlap covering the site.
 if(best<.99*total||span<std::max(a,b)||span<=p||span-1-p>=b)return false;
 const auto k=span-1-p;
 if(x.seq[p]!=yr[k])return false;
 // Under uniform base frequencies and independent symmetric errors,
 // the likelihoods for the agreed base and the three alternatives are
 // proportional to (1+3r1)(1+3r2) and (1-r1)(1-r2) per alternative.
 const double u=reliability[(unsigned char)x.qual[p]],v=ry[k];
 double hit=(1.+3.*u)*(1.+3.*v);
 return best*hit>=.99*total*(hit+3.*(1.-u)*(1.-v)) ? span : 0;
}
