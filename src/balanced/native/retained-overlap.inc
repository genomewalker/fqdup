#include "register-mask.hpp"
void correct_interior_overlap(const Record& x,const Record& y,array<string,5>& data,const size_t (&previous)[3]){
 constexpr View dna="ACGT",rc="TGCA";
 auto medium=[](View q){return any_of(q.begin(),q.end(),[](char c){return c>=44&&c<=52;});};
 if(!medium(x.qual)&&!medium(y.qual))return;
 size_t sx=data[2].find('\n',previous[1])+1,sy=data[3].find('\n',previous[2])+1;
 int lx=int(data[2].find('\n',sx)-sx),ly=int(data[3].find('\n',sy)-sy);
 if(min(lx,ly)<32||max(lx,ly)>512)return;
 char rev[512];for(int j=0;j<ly;++j){auto b=dna.find(y.seq[j]);rev[j]=b==View::npos?'?':rc[b];}
 RegisterMask left_mask(x.seq,x.qual,lx,false),right_mask(y.seq,y.qual,ly,true);
 int selected=0,selected_diff=0;
 for(int n=max(lx,ly);n<=lx+ly-32;++n){
  int from=n-ly,span=lx-from,seen=0,diff=0,thirds[3]{},bases=0;
  if(!left_mask.possible(right_mask,from,span))continue;
  for(int i=from;i<lx;++i){
   int j=n-1-i;if(min(x.qual[i],y.qual[j])<58)continue;
   auto b=dna.find(x.seq[i]);if(b==View::npos||rev[j]=='?')continue;
   if(x.seq[i]!=rev[j]){if(++diff>2)break;continue;}
   ++seen;++thirds[(i-from)*3/span];bases|=1<<b;
  }
  if(diff>2||seen<24||diff*32>seen||thirds[0]<5||thirds[2]<5||__builtin_popcount(bases)<3)continue;
  if(selected)return;
  selected=n;selected_diff=diff;
 }
 if(!selected||selected_diff)return;
 for(int i=max(12,selected-ly);i<min(lx,selected-12);++i){
  int j=selected-1-i;
  int low=min(x.qual[i],y.qual[j]),high=max(x.qual[i],y.qual[j]);
  if(low<44||low>52||high<68||x.seq[i]==rev[j]||rev[j]=='?')continue;
  auto b=dna.find(x.seq[i]);if(b==View::npos||data[2][sx+i]!=x.seq[i]||data[3][sy+j]!=y.seq[j])continue;
  if(x.qual[i]<y.qual[j])data[2][sx+i]=rev[j];
  else data[3][sy+j]=rc[b];
 }
}
