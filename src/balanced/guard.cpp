// Guarded one-substitution consensus. All updates are staged until votes finish.
// Equal-length strings differing at exactly one base share a half. Hashes
// nominate candidates only. Compare full strings before using a witness.
#include <bits/stdc++.h>
#include <immintrin.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <sys/mman.h>
#include "protect.hpp"
#include "packed.hpp"
#include "range.hpp"
#include "backing.hpp"
using namespace std;
using U=uint32_t;
using L=uint64_t;
struct File{
 int fd;
 explicit File(const string& s,int flags=O_RDONLY):fd(open(s.c_str(),flags,0600)){if(fd<0)throw runtime_error("open "+s);}
 ~File(){if(fd>=0)close(fd);}
 size_t read(void* buf,size_t n,L off)const{
   auto b=pread(fd,buf,n,off);if(b<0)throw runtime_error("read");return b;
 }
 string seq(L off,U n)const{char buf[256];if(n>255||read(buf,n,off)!=n)throw runtime_error("sequence");return {buf,n};}
 void patch(L p,char from,char to){
   char c;if(read(&c,1,p)!=1||c!=from||pwrite(fd,&to,1,p)!=1)throw runtime_error("patch");
 }
};
void check(bool v,const char* s){if(!v)throw runtime_error(s);}
// Optional, explicitly calibrated external molecule membership assertions.
// No inference from read names, endpoints, raw UMIs, or repeated letters.
struct Link {
 string id;
 static constexpr int absent=-1, invalid=-2;
 int q=absent;
 bool operator==(const Link&) const = default;
};
Link parse_link(string_view h){
 constexpr string_view prefix="FQL:Z:";
 Link hit;
 auto p=h.find_first_of(" \t");
 while(p!=h.npos){
  h.remove_prefix(p+1);p=h.find_first_of(" \t");
  auto f=h.substr(0,p);
  if(!f.starts_with("FQL:"))continue;
  if(hit.q!=Link::absent||!f.starts_with(prefix))return {string{},Link::invalid};
  f.remove_prefix(prefix.size());
  auto c=f.find(':');
  if(c==f.npos||c==0||c>64)return {string{},Link::invalid};
  auto id=f.substr(0,c),z=f.substr(c+1);
  if(id.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")!=id.npos||
     z.empty()||z.size()>2||z.find_first_not_of("0123456789")!=z.npos)return {string{},Link::invalid};
  int q=0;for(char x:z)q=10*q+x-'0';
  if(q>60)return {string{},Link::invalid};
  hit={string(id),q};
 }
 return hit;
}
struct Read{string seq,q;Link link;};
Read raw(const File& f,L off){
 // Backing records are immutable. Only a long literal needs more than
 // the maximum encoded size to include all four FASTQ lines.
 char buf[4096];
 constexpr size_t probe=backing::max_physical;
 static_assert(probe<=sizeof buf);
 auto b=f.read(buf,probe,off);
 if(b==probe&&buf[0]!=0&&count(buf,buf+probe,char(10))<4)
   b+=f.read(buf+probe,sizeof buf-probe,off+probe);

 string_view r(buf,b);backing::Record decoded;
 if(b>=3&&buf[0]==0){check(backing::complete(r),"spool");r=decoded.materialize(r);}
 auto h=r.find('\n');check(h!=r.npos&&r.front()=='@',"header");
 auto e=r.find('\n',h+1);check(e!=r.npos&&r.substr(e,3)=="\n+\n","raw");
 size_t n=e-h-1;check(r.size()>e+n+3&&r[e+n+3]=='\n',"quality");
 return {string(r.substr(h+1,n)),string(r.substr(e+3,n)),parse_link(r.substr(0,h))};
}
double phred[256][2];
void init(){
 for(int i=0;i<256;i++){
  const double p=min(.75,pow(10.,(33.-i)/10.));
  phred[i][0]=p/3;phred[i][1]=1-p;
 }
}
double prob(char v,char q,char x){return v=='N'?.25:phred[(unsigned char)q][v==x];}
char rc(char v){switch(v){case 'A':return 'T';case 'T':return 'A';case 'C':return 'G';case 'G':return 'C';default:return 'N';}}
struct Member {Link tag;array<double,4> logL{};};
Member member(const Read& a,const Read& b,U j,U k) {
 Member m;
 if(a.link.q<0 || !(a.link==b.link))return m;
 m.tag=a.link;
 for(int h=0;h<4;++h){
  char x="ACGT"[h];
  m.logL[h]=log(prob(a.seq[j],a.q[j],x))+log(prob(rc(b.seq[k]),b.q[k],x));
 }
 return m;
}
// Bound risk for each donor separately. Never multiply repeated donor votes.
// q is a calibrated upper error bound for membership given selected evidence.
bool safe_link(const Member& a,const Member& b,char d){
 if(a.tag.id.empty()||a.tag.id!=b.tag.id)return false;
 double eps=min(1.,pow(10.,-a.tag.q/10.)+pow(10.,-b.tag.q/10.));
 if(eps>=.01)return false;
 double sum=0,proposed=0;
 for(int h=0;h<4;++h){
  double w=exp(a.logL[h]+b.logL[h]);sum+=w;
  if("ACGT"[h]==d)proposed=w;
 }
 return sum>0 && (1.-eps)*proposed>=.99*sum;
}


double tail(const Read& a,U n,const char* ad){
 double l=0;
 for(U i=0;i<12&&n+i<a.seq.size();i++)l+=log(4.*prob(a.seq[n+i],a.q[n+i],ad[i]));
 return l;
}
// Use the same fragment placement after removing the disputed site.
// The denominator includes the unrelated hypothesis and every other shift.
bool overlap_evidence(const Read& a,const Read& b,U n,U j) {
 const U la=a.seq.size(),lb=b.seq.size();
 if(n<la||n<lb||n>=la+lb)return false;
 const U h=la+lb-n;
 const double limit=log(2e6*max(la,lb));
 if((h-1)*log(4.)<limit)return false;
 auto score=[&](U length,bool mask) {
  double z=0;
  for(U i=0;i<length;i++){
   const U p=la-length+i,q=lb-i-1;
   const char x=a.seq[p],y=rc(b.seq[q]);
   if((mask&&p==j)||x=='N'||y=='N')continue;
   double u=(4*prob(x,a.q[p],x)-1)/3,v=(4*prob(y,b.q[q],y)-1)/3;
   z+=log(1+(x==y?1.:-1./3)*u*v);
  }
  return z;
 };
 const double threshold=score(h,true)-limit;
 if(threshold<0)return false;
 double alt=1.;
 for(U i=1;i<=min(la,lb);i++)if(i!=h){
  alt+=exp(score(i,false));
  if(log(alt)>threshold)return false;
 }
 return true;
}

using Obs=array<double,2>;
struct Mates {
 L left=UINT64_MAX,right=UINT64_MAX;
 Read a,b;
};

bool observe(Mates& pair,const File& f,const File& g,L x,L y,U n,U j,char s,char d,Obs& p,bool query,bool& witness,Member& anchor){
 if(x==UINT64_MAX)return false;
 if(pair.left!=x||pair.right!=y){
    pair.a=raw(f,x);pair.b=raw(g,y);
    pair.left=x;pair.right=y;
 }
 const Read& a=pair.a;const Read& b=pair.b;

 const U k=n-1-j;
 if(n>=a.seq.size()||n>=b.seq.size()){
  if(n<a.seq.size()||n<b.seq.size()||j>=a.seq.size()||k>=b.seq.size())return false;
  const char x1=a.seq[j],x2=rc(b.seq[k]);
  if(query){
   if(a.q[j]!=b.q[k]||!((x1==s&&x2==d)||(x1==d&&x2==s)))return false;
   anchor=member(a,b,j,k);
   if(anchor.tag.id.empty())return false;
   witness=true;
  }else if(!witness||x1!=d||x2!=d||!safe_link(anchor,member(a,b,j,k),d))return false;
  if(!overlap_evidence(a,b,n,j))return false;
 }else{
  if(witness)return false;
  double l=tail(a,n,"AGATCGGAAGAG"),r=max(tail(b,n,"AGATCGGAAGAG"),tail(b,n,"GGAAGAGCGTCG"));
  if(l<=0||r<=0||l+r<log(2e6*max(a.seq.size(),b.seq.size())))return false;
 }

 auto likelihood=[&](char c){return prob(a.seq[j],a.q[j],c)*prob(rc(b.seq[k]),b.q[k],c);};
 double a0=likelihood(s),a1=likelihood(d),m=max(a0,a1);
 p={a0/m,a1/m};return true;
}
// Bounded influence at one disputed site. The Q20 edit budget is a
// design choice. It does not estimate a mutation rate or a genealogy.
constexpr unsigned edit_error_denominator = 100;
constexpr double alt_weight = 1.0 / (3 * edit_error_denominator);
constexpr double edit_odds = edit_error_denominator - 1;
constexpr char edited_quality = 33 + 20;
static_assert(edit_error_denominator == 100 && edited_quality == '5');

bool supports_edit(const Obs* rows, U n) {
    // observe() max-normalizes the two likelihoods within each pair.
    // A fully conflicting observation limits support to alt_weight.
    // Two such observations cannot pass, regardless of donor count.
    double keep = 1.0, change = 1.0;
    for (U i = 0; i < n; ++i) {
        const auto [s, d] = rows[i];
        keep   *= (1 - alt_weight) * s + alt_weight * d;
        change *= (1 - alt_weight) * d + alt_weight * s;
    }
    return change >= edit_odds * (keep + alt_weight * alt_weight);
}
bool repeated(const string& s){
 int n=s.size();if(n<2||s.find_first_not_of("ACGT")!=s.npos)return true;
 double den[256]{};
 for(auto b:string("ACTG"))den[(int)b]=log((count(s.begin(),s.end(),b)+.5)/(n+2));
 double threshold=log(1000.*(n-1));
 for(int d=1;d<n;d++){
   int m=0,e=0;double z=0;
   for(int i=d;i<n;i++){
     if(s[i]==s[i-d]){z+=log((m+.5)/(m+e+1))-den[(int)s[i]];m++;}
     else {z+=log((e+.5)/(3*(m+e+1)))-den[(int)s[i]];e++;}
   }
   if(z>=threshold)return true;
 }
 return false;
}
U digest(const char* x,U n){
 L h=0;
 while(n>=8){L v;memcpy(&v,x,8);h=_mm_crc32_u64(h,v);x+=8;n-=8;}
 while(n--)h=_mm_crc32_u8(h,*x++);
 return h;
}
struct Slot{L pos,x,y;U h[2];};
static_assert(sizeof(Slot)==32);
const L extraBit=1ULL<<63;
// All writers finish before the reader phase. Choose a single disk layout
// from file extents before launching any writer. Keep Slot for voting.
struct SmallSlot {U pos,x,y,h[2];};
static_assert(sizeof(SmallSlot)==20);
static bool narrow=false;
constexpr bool fits(L merged,L left,L right){
    return merged<=UINT32_MAX && left<=UINT32_MAX && right<=UINT32_MAX;
}
inline size_t stride(){return narrow?sizeof(SmallSlot):sizeof(Slot);}
inline SmallSlot encode(const Slot& row){
    if(row.pos&extraBit){
        check((row.pos^extraBit)<UINT32_MAX&&row.x==UINT64_MAX&&row.y==UINT64_MAX,"invalid insertion offsets");
        return {U(row.pos),UINT32_MAX,UINT32_MAX,{row.h[0],row.h[1]}};
    }
    check(row.pos<UINT32_MAX&&row.x<UINT32_MAX&&row.y<UINT32_MAX,"invalid source offsets");
    return {U(row.pos),U(row.x),U(row.y),{row.h[0],row.h[1]}};
}
inline Slot expand_slot(const SmallSlot& r){
    if(r.x==UINT32_MAX){
        check(r.y==UINT32_MAX,"invalid inserted slot");
        return {extraBit|r.pos,UINT64_MAX,UINT64_MAX,{r.h[0],r.h[1]}};
    }
    return {r.pos,r.x,r.y,{r.h[0],r.h[1]}};
}
inline Slot read_slot(int fd,U i){
    const L off=L(i)*stride();
    if(narrow){
        SmallSlot v;
        check(pread(fd,&v,sizeof v,off)==sizeof v,"small slot");
        return expand_slot(v);
    }
    Slot v;
    check(pread(fd,&v,sizeof v,off)==sizeof v,"slot");
    return v;
}

// For a labelled vote require a calibrated assertion for every pair.
// A missing or malformed field must never masquerade as an unlabelled vote.
// Round each bound up to the resolution of the best allowed label (Q60).
// Integer summation makes the strict boundary independent of donor order.
struct Membership {
 static constexpr L scale=1000000;
 string id;
 L risk=0;
 bool unlabelled=true;
 void add(const Mates& pair){
  // Continue tracking label presence even after the risk sum saturates.
  unlabelled &= pair.a.link.q==Link::absent && pair.b.link.q==Link::absent;
  if(risk>=scale/edit_error_denominator)return;
  const auto& a=pair.a.link;
  if(a.id.empty() || a!=pair.b.link || (!id.empty() && id!=a.id)){
   risk=scale;
   return;
  }
  if(id.empty())id=a.id;
  static const auto units=[]{
   array<L,61> v{};
   for(int q=0;q<=60;++q)v[q]=L(ceil(pow(10.,(60-q)/10.)));
   return v;
  }();
  risk+=units[a.q];
 }
 bool trusted() const {return !id.empty() && risk<scale/edit_error_denominator;}
};

struct Patch {
 L pos;
 U n,j;
 char before,after;
 bool witness;
 char left_q=0,right_q=0;  // FASTQ bytes, both zero unless both mates called before
 U donors=0;
 bool linked=false, stable=false;
};

// A single cycle artifact must not turn a clone into two witnesses.
// Compare insert measurements outside the disputed calls. The set of
// variable cycles is independent of which voter we compare against.
struct Donors {
 string reference;
 U first_cycle=UINT32_MAX;
 double weakest=0;
 bool diverse=false;

 void add(const Mates& p,U n,U j,const Obs& v){
  weakest=max(weakest,v[0]); // 1 if tied or opposed
  if(diverse || weakest==1)return;
  if(reference.empty()){
   reference.reserve(4*n);
   for(auto* r:{&p.a,&p.b}){
    reference.append(r->seq,0,n);
    reference.append(r->q,0,n);
   }
   return;
  }
  for(U i=0;i<n;++i){
   const bool a=i!=j && (p.a.seq[i]!=reference[i] || p.a.q[i]!=reference[n+i]);
   const bool b=i!=n-1-j && (p.b.seq[i]!=reference[2*n+i] || p.b.q[i]!=reference[3*n+i]);
   if(!a && !b)continue;
   if(first_cycle==UINT32_MAX)first_cycle=i;
   else if(i!=first_cycle){diverse=true;break;}
  }
 }

 bool stable(Obs query) const {
  if(!diverse || weakest>=1)return false;
  // All voters favour the proposed base, so y=1 and x<=weakest.
  // Lower-bound D and upper-bound K for ANY two of those voters.
  const double a=1-alt_weight;
  const double k=a*query[0]+alt_weight*query[1];
  const double d=a*query[1]+alt_weight*query[0];
  const double upper=a*weakest+alt_weight;
  return d*a*a >= edit_odds*(k*upper*upper+alt_weight*alt_weight);
 }
};

bool transversion(char a,char b){
 auto purine=[](char base){return base=='A'||base=='G';};
 return purine(a)!=purine(b);
}

// Only the sparse, contested calls need a name. The byte address is
// authoritative even for duplicate names or headers with comments.
string merged_id(const File& merged,L pos){
 check(pos>=2,"missing merged header");
 L end=pos-1,begin=end;
 while(begin){
  size_t n=min<L>(begin,255);
  auto chunk=merged.seq(begin-n,n);
  auto nl=chunk.rfind('\n');
  begin-=n;
  if(nl!=string::npos){begin+=nl+1;break;}
 }
 string header(end-begin,char{});
 check(!header.empty() && merged.read(header.data(),header.size(),begin)==header.size() &&
       header.front()=='@',"merged allele header");
 string_view name(header);
 name.remove_prefix(1);
 return string(name.substr(0,name.find_first_of(" \t\r")));
}
constexpr U max_donors=128;
struct Bucket{U kept=0,reduced=0;int fd=-1;L rows=0;size_t bytes=0;vector<Patch> edits;L censored=0;
 L sum_squares=0;
 // Depth d counts donors, excluding the disputed singleton. The last
 // bin includes every signature with more than max_donors copies.
 array<L,max_donors+2> copies_by_depth{};
 array<U,max_donors+1> proposals{};
 U accepted_depth=0;

 void select_unlabelled(){
  if(!sum_squares)return;
  using Wide=unsigned __int128;
  // Largest integer m with 100*m*sum_squares < rows^2.
  L room=(Wide(rows)*rows-1)/(Wide(edit_error_denominator)*sum_squares);
  L deeper=accumulate(copies_by_depth.begin(),copies_by_depth.end(),L{});
  for(U d=2;d<=max_donors;++d){
   deeper-=copies_by_depth[d];
   // A row at multiplicity c can have d other matches only if c>d.
   // Every deeper approval also spends one unit of this allowance.
   // room is the least remaining slack over all bounds seen so far.
   room=min(room,deeper ? (deeper-1)/edit_error_denominator : L{});
   if(proposals[d]>room)break;
   room-=proposals[d];
   accepted_depth=d;
  }
 }
};
Bucket bucket[256];
struct Window{
 const File &f; L start=0,end=0;char buf[65536];
 const char* at(L pos,U n){
  if(pos<start||pos+n>end){start=pos;end=start+f.read(buf,sizeof buf,pos);check(pos+n<=end,"window");}
  return buf+(pos-start);
 }
};
bool use_length[256];
double log_cut[256];
bool eligible(const string& s){
 int n=s.size();int c[4]{};
 for(char b:s){
   int i=b=='A'?0:b=='C'?1:b=='G'?2:b=='T'?3:-1;
   if(i<0)return false;
   c[i]++;
 }
 // Convexity of c log c: the most probable neighbor moves one
 // observation from the smallest nonempty count to the largest.
 sort(c,c+4);
 for(int i=0;i<3;i++)if(c[i]){c[i]--;c[3]++;break;}
 double ll=0;for(int u:c)if(u)ll+=u*log(double(u)/n);
 return ll<=log_cut[n];
}
struct Spill{

 static constexpr U limit=256;
 struct Page {unique_ptr<unsigned char[]> data;U used=0;};
 unique_ptr<Page[]> pages{new Page[256]};
 void flush(U n){
  auto& page=pages[n];if(!page.used)return;
  auto bytes=page.used*stride();check(write(bucket[n].fd,page.data.get(),bytes)==(ssize_t)bytes,"index write");
  page.used=0;
 }
 void add(U n,const char* s,L pos,L a,L b){
  if(n<2||n>255||!use_length[n])return;
  auto& page=pages[n];
  if(!page.data)page.data.reset(new unsigned char[limit*stride()]);
  auto* dst=page.data.get()+stride()*page.used++;
  const Slot row{pos,a,b,{digest(s,n/2),digest(s+n/2,n-n/2)}};
  if(narrow){const auto r=encode(row);memcpy(dst,&r,sizeof r);}
  else memcpy(dst,&row,sizeof row);
  if(page.used==limit)flush(n);
 }
 void finish(){for(U n=2;n<256;n++)flush(n);}
};
struct IndexRow{U next[2];};
U mix(U x){x^=x>>16;x*=0x7feb352dU;x^=x>>15;return x;}
struct Memory {
 char* p;size_t n;
 explicit Memory(size_t bytes):n(bytes){
  p=static_cast<char*>(mmap(nullptr,n,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0));
  check(p!=MAP_FAILED,"index alloc");
 }
 ~Memory(){munmap(p,n);}
};

// Distinct identical hash pairs appear only once in the half indexes.
// Keep addresses on disk. A matching digest never suffices for an edit.
struct Entry{U h[2],next[2],full,duplicate;};
U width(L m){U w=1;while(w<=m/2)w*=2;return w;}
L arena_bytes(L m){return m*sizeof(Entry)+L(width(m))*sizeof(U)*3;}
U fullkey(U a,U b){return mix(a+0x9e3779b9u*mix(b));}
struct Delta{
 vector<U> words;
 array<U,4096> set{};
 void build(U length){
  // The xor of two CRCs initialized with zero is the CRC of the xor.
  // A single substitution contributes one nonzero byte at one position.
  string alpha="ACGTN";
  for(char a:alpha)for(char b:alpha)if(a<b){
   U v=_mm_crc32_u8(0,a^b);
   for(U j=0;j<length;j++,v=_mm_crc32_u8(v,0)){
    check(v!=0,"invalid delta");
    U i=mix(v)&4095;while(set[i]&&set[i]!=v)i=(i+1)&4095;
    if(!set[i]){set[i]=v;words.push_back(v);}
   }
  }
 }
 bool has(U v)const{
   if(!v)return false;
   U i=mix(v)&4095;while(set[i]&&set[i]!=v)i=(i+1)&4095;
   return set[i]==v;
 }
};
#include "screen.hpp"
void resolve(U n,const File& merged,const File& extra,const File& left,const File& right){
 auto& b=bucket[n];U m=b.rows,cap=width(m);
 Memory storage(b.bytes);
 Screen screen(storage.p,m,cap);
 constexpr U chunk=1024;
 auto load_hashes=[&](auto tag){
   using Wire=decltype(tag);
   Wire block[chunk];
   for(U ii=0;ii<m;ii+=chunk){
     U count=min(chunk,m-ii);
     size_t size=count*sizeof(Wire);
     check(pread(b.fd,block,size,L(ii)*sizeof(Wire))==(ssize_t)size,"slot batch");
     for(U z=0;z<count;z++)screen.note(ii+z,block[z].h);
   }
 };
 if(narrow)load_hashes(SmallSlot{});else load_hashes(Slot{});
 screen.select();

 b.kept=screen.kept;b.reduced=screen.reduced;
 Entry* r=screen.entries;
 auto* heads=screen.heads;
 auto bin=[&](U i,int t){return t*cap+(mix(r[i].h[t])&(cap-1));};
 auto findkey=[&](U a,U b){
  U id=heads[cap*2+(fullkey(a,b)&(cap-1))];
  while(id&&(r[id-1].h[0]!=a||r[id-1].h[1]!=b))id=r[id-1].full;
  return id;
 };
 for(U i=0;i<screen.kept;++i){
   U h[2];memcpy(h,screen.packed(screen.original(i)),8);
   U x=h[0],y=h[1];
   new(r+i) Entry{};
   U prev=findkey(x,y);
   if(prev){
    auto& p=r[prev-1];r[i].duplicate=p.duplicate;p.duplicate=i+1;continue;
   }
   r[i].h[0]=x;r[i].h[1]=y;
   auto& f=heads[cap*2+(fullkey(x,y)&(cap-1))];r[i].full=f;f=i+1;
   for(int t=0;t<2;t++){auto& h=heads[bin(i,t)];r[i].next[t]=h;h=i+1;}
 }
 screen.release();
 // A vote can look up the donor before evaluating the query. Keep both
 // the slot and the sequence by value across other lookups. A mate
 // reference lives only inside observe, which makes no nested lookups.
 struct View{U tag=UINT32_MAX;Slot slot{};string bases;Mates mates;};
 constexpr U count=512;
 vector<View> views;
 auto at=[&](U i)->View&{
    if(views.empty())views.resize(count);
    return views[i&(count-1)];
 };
 auto get=[&](U i){
    View& v=at(i);
    if(v.tag!=i){
      v.slot=read_slot(b.fd,screen.original(i));
      v.tag=i;v.bases.clear();
    }
    return v.slot;
 };
 auto seq=[&](U i,const Slot& w){
    View& v=at(i);
    check(v.tag==i,"stale slot");
    if(v.bases.empty())v.bases=(w.pos&extraBit)?extra.seq(w.pos^extraBit,n):merged.seq(w.pos,n);
    return v.bases;
 };
 Delta changes[2];changes[0].build(n/2);changes[1].build(n-n/2);
 // Traverse the distinct keys, with one query per singleton. When
 // one half has a large bucket, enumerate the substitution deltas.
 b.sum_squares=b.rows;
 for(U h=2*cap;h<3*cap;h++)for(U root=heads[h];root;root=r[root-1].full){
   const U i=root-1;
   if(r[i].duplicate){
    // Screen discards only singletons. A hash collision can only
    // lower the effective count. All donor matches still use bytes.
    L copies=1;
    for(U id=r[i].duplicate;id;id=r[id-1].duplicate)++copies;
    b.sum_squares+=copies*(copies-1);
    b.copies_by_depth[min<L>(copies,max_donors+1)]+=copies;
    continue;
   }
   Slot q{};string s,donor;char q1=0,q2=0;
   Membership membership;
   Donors donors;
   bool complete=true;
   bool witness=false,veto=false;U j=0,k=0,unique_key=0;Obs evidence[max_donors+1];Member anchor;
   auto examine=[&](U t,U key){
    U u=key-1;
    if(!changes[1-t].has(r[u].h[1-t]^r[i].h[1-t]))return;
    if(s.empty()){
     q=get(i);if(q.pos&extraBit){veto=true;return;}
     s=seq(i,q);
    }
    for(U id=key;id;id=r[id-1].duplicate){
     auto w=get(id-1);
     auto d=seq(id-1,w);
     U z=0;while(z<n&&s[z]==d[z])++z;
     if(z==n){veto=true;return;}
     if(memcmp(s.data()+z+1,d.data()+z+1,n-1-z))continue;
     if(!k){
       if(rc(s[z])=='N'||rc(d[z])=='N'){veto=true;return;}
       donor=d;j=z;
       if(!r[u].duplicate)unique_key=key;
       if(!observe(at(i).mates,left,right,q.x,q.y,n,j,s[j],d[j],evidence[0],true,witness,anchor)){veto=true;return;}
       // Save the two observations before donor lookup can evict the query.
       const auto& pair=at(i).mates;
       if(pair.a.seq[j]==s[j] && rc(pair.b.seq[n-1-j])==s[j]){
        q1=pair.a.q[j];q2=pair.b.q[n-1-j];
        membership.add(pair);
       }
       k=1;
     }else if(d!=donor){veto=true;return;}
     Obs p;
     if(observe(at(id-1).mates,left,right,w.x,w.y,n,j,s[j],d[j],p,false,witness,anchor)){
      if(k>max_donors){veto=true;return;}
      evidence[k++]=p;
      if(q1){
       const auto& pair=at(id-1).mates;
       membership.add(pair);
       if(complete && membership.unlabelled && transversion(s[j],donor[j]))
        donors.add(pair,n,j,p);
      }
     }else{
      complete=false;
      if(witness){veto=true;return;}
     }
    }
   };
   for(U t=0;t<2&&!veto;t++){
    U first=heads[bin(i,t)],size=screen.missing(bin(i,t));
    for(U id=first;id&&size<64;id=r[id-1].next[t])++size;
    if(size<64){
      for(U id=first;id&&!veto;id=r[id-1].next[t]){
       if(id!=root && r[id-1].h[t]==r[i].h[t])examine(t,id);
      }
    }else{
      for(U diff:changes[1-t].words){
        U id=findkey(r[i].h[0]^(t?diff:0),r[i].h[1]^(t?0:diff));
        if(id)examine(t,id);
        if(veto)break;
      }
    }
   }
   if(veto||k<2||(k==2&&!unique_key)||!eligible(s)||!eligible(donor))continue;
   sort(evidence+1,evidence+k);
   if(supports_edit(evidence,k)&&!repeated(donor)&&!repeated(s))
   {
    // When just two observations support a decision, demand a reciprocal
    // isolated pair. Likelihood, never order, selects which one to change.
    if(k==2){
     const U u=unique_key-1;
     auto rival=[&](U id){
      if(!id||id==root||id==unique_key)return false;
      for(;id;id=r[id-1].duplicate){
       const auto z=seq(id-1,get(id-1));
       U e=0;
       for(U p=0;p<n&&e<=1;p++)e+=(z[p]!=donor[p]);
       if(e<=1)return true;
      }
      return false;
     };
     for(U t=0;t<2&&!veto;t++){
      U first=heads[bin(u,t)],size=screen.missing(bin(u,t));
      for(U id=first;id&&size<64;id=r[id-1].next[t])++size;
      if(size<64){
       for(U id=first;id&&!veto;id=r[id-1].next[t])
        if(r[id-1].h[t]==r[u].h[t]&&changes[1-t].has(r[id-1].h[1-t]^r[u].h[1-t]))
         veto=rival(id);
      }else{
       for(U diff:changes[1-t].words){
        if(rival(findkey(r[u].h[0]^(t?diff:0),r[u].h[1]^(t?0:diff)))){
         veto=true;
         break;
        }
       }
      }
     }
     if(veto)continue;
    }
    const bool stable=q1 && complete && membership.unlabelled && donors.stable(evidence[0]);
    if(stable)++b.proposals[k-1];
    b.edits.push_back({q.pos,n,j,s[j],donor[j],witness,q1,q2,k-1,membership.trusted(),stable});
   }

 }
}

template<class Work>void pool(U jobs,Work f){
 vector<future<void>> tasks;
 for(U i=0;i<jobs;i++)tasks.push_back(async(launch::async,[&,i]{f(i);}));
 for(auto& task:tasks)task.get();
}
struct Slice{string file;compact_anchor::Mark a,b;};
#include "fused.hpp"
int main(int argc,char**argv)try{
 const bool preserve=argc==6 && string_view(argv[5])=="--preserve-alleles";
 const bool consensus=argc==6 && string_view(argv[5])=="--copy-consensus";
 check(argc==5||preserve||consensus,"arguments");init();
 const L pairs=stoull(argv[4]);
 for(U i=2;i<=255;i++){
   log_cut[i]=log(1e-5/(max<L>(2,pairs)-1)/(1+3*i));
   use_length[i]=-double(i)*log(4.)<=log_cut[i];
 }

 auto now=[](){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();};
 double start=now();
 string dir=argv[1],out=dir+"/out",trim=dir+"/trim";
 File merged(out+"/merged.fq",O_RDWR),left(argv[2]),right(argv[3]);
 for(U i=2;i<=255;i++){
   auto p=dir+"/guard."+to_string(i);
   int f=open(p.c_str(),O_RDWR|O_CREAT|O_EXCL|O_APPEND,0600);
   check(f>=0&&!unlink(p.c_str()),"scratch index");bucket[i].fd=f;
 }
 vector<Slice>slices;size_t canonical=0;
 for(auto name:{"/anchors.packed","/exception.packed"}){
   auto p=out+name;
   ifstream ranges(p+".ranges",ios::binary);
   compact_anchor::Mark a,b;
   check(bool(ranges.read((char*)&a,sizeof a))&&a.row==0&&a.offset==8,"marks");
   while(ranges.read((char*)&b,sizeof b)){slices.push_back({p,a,b});a=b;}
   check(ranges.eof()&&!ranges.gcount(),"truncated ranges");
   if(string_view(name)=="/anchors.packed")canonical=slices.size();
 }
 File extra(trim+"/added.fq");
 Layout plan(trim+"/insert.bin",merged.fd,extra.fd);
 narrow=fits(plan.original+plan.added,Layout::extent(left.fd),Layout::extent(right.fd));
 build_index(merged,extra,plan,slices,canonical,trim+"/merged.fq");


 {
  Spill spill;
  ifstream f(trim+"/added.fq");string h,s,p,q;
  while(getline(f,h)){
    L addr=f.tellg();check(bool(getline(f,s)&&getline(f,p)&&getline(f,q))&&p=="+"&&q.size()==s.size(),"insertion");
    spill.add(s.size(),s.data(),extraBit|addr,UINT64_MAX,UINT64_MAX);
  }
  check(f.eof(),"insertions");spill.finish();
 }
 double middle=now();
 L count=0,large=0;
 vector<U> pending;
 constexpr L budget=60ULL*1024*1024;
 for(U n=2;n<256;n++){
  auto& b=bucket[n];auto bytes=lseek(b.fd,0,SEEK_END);
  check(bytes>=0&&bytes%stride()==0,"file size");b.rows=bytes/stride();count+=b.rows;
  if(b.rows<3)continue;

  b.bytes=arena_bytes(b.rows);
  if(b.bytes>budget){large+=b.rows;continue;}
  pending.push_back(n);
 }
 check(!large,"insufficient bounded index capacity");
 sort(pending.begin(),pending.end(),[](int a,int b){return bucket[a].bytes>bucket[b].bytes;});
 // Bound concurrent scratch arenas. A large bucket uses all permits
// and runs alone, with the original per-bucket limit and layout.
constexpr L permits=28ULL*1024*1024;
auto charge=[&](U i){return min<L>(bucket[i].bytes,permits);};
mutex lock;condition_variable changed;L available=permits;

 bool abort=false;
 pool(12,[&](U){
  for(;;){
   U n=0;
   {unique_lock lk(lock);
    changed.wait(lk,[&]{return abort||pending.empty()||charge(pending.back())<=available;});
    if(abort||pending.empty())return;
    auto it=find_if(pending.begin(),pending.end(),[&](U i){return charge(i)<=available;});
    n=*it;pending.erase(it);available-=charge(n);
   }
   try{resolve(n,merged,extra,left,right);}
   catch(...){unique_lock lk(lock);abort=true;changed.notify_all();throw;}
   {unique_lock lk(lock);available+=charge(n);changed.notify_all();}
  }
 });
 double reduce=now();
 if(getenv("FQ_SCREEN_MEASURE")){
   L used=0,total=0,dense=0;
   for(auto n:pending){total+=bucket[n].rows;used+=bucket[n].kept;dense+=!bucket[n].reduced;}
   cerr<<"half_screen total="<<total<<" retained="<<used<<" fallback_buckets="<<dense<<"\n";
 }
 L changes=0,over=0,tied=0;
 auto original_quality=[&](const Patch& e){
  char q;
  check(merged.read(&q,1,e.pos+e.j+e.n+3)==1&&q>=33&&q<=126,"quality original");
  return q;
 };
 auto apply=[&](const Patch& e,char q){
  L off=e.pos+e.j;
  merged.patch(off,e.before,e.after);
  if(q>edited_quality)merged.patch(off+e.n+3,q,edited_quality);
  changes++;tied+=e.witness;
 };
 vector<const Patch*> disputed;
 for(U n=2;n<256;n++){
  auto& b=bucket[n];over+=b.censored;
  if(!preserve && !consensus)b.select_unlabelled();
  for(const auto&e:b.edits){
   if(e.left_q)disputed.push_back(&e);
   else apply(e,original_quality(e));
  }
  check(!close(b.fd),"bucket close");
 }
 // All votes are frozen. A retained singleton cannot affect another vote.
 // The late journal only covers non-read-through pairs with a disagreement.
 sort(disputed.begin(),disputed.end(),[](auto a,auto b){return a->pos<b->pos;});
 ofstream records;
 records.exceptions(ios::failbit|ios::badbit);
 records.open(dir+"/final/alleles.tsv");
 records<<"sequence_offset\tread_id\tlength\tposition\tobserved\tobserved_q\tproposed\tproposed_q\tr1_q\tr2_q\tdonors\taction\n";
 L previous=0;
 for(auto ptr:disputed){
  const auto& e=*ptr;
  check(e.pos>previous,"duplicate allele offset");
  previous=e.pos;
  const auto q=original_quality(e);
  const bool bounded=e.stable && e.donors<=bucket[e.n].accepted_depth;
  const bool retain=preserve || (!consensus && !e.linked && !bounded);
  records<<e.pos<<'\t'<<merged_id(merged,e.pos)<<'\t'<<e.n<<'\t'<<e.j+1<<'\t'
         <<e.before<<'\t'<<q-33<<'\t'<<e.after<<'\t'<<min(q,edited_quality)-33<<'\t'
         <<e.left_q-33<<'\t'<<e.right_q-33<<'\t'<<e.donors<<'\t'
         <<(retain?"retained":"applied")<<'\n';
  if(!retain)apply(e,q);
 }
 records.close();
 // After every family and external witness vote. Only staging bytes change.
 ifstream actions(out+"/late.m",ios::binary);
 check(bool(actions),"late merged journal");
 Protection item;
 L restored=0;
 while(actions.read(reinterpret_cast<char*>(&item),sizeof item)){
   L p=plan.translated(item.offset)+item.j;
   char c,q;
   check(merged.read(&c,1,p)==1&&merged.read(&q,1,p+item.span+3)==1&&q>=33&&q<=126,"protected merged site");
   if(c==item.base||c=='N')continue;
   merged.patch(p,c,item.base);
   const char cap=min({q,item.q1,item.q2,edited_quality});
   if(q!=cap)merged.patch(p+item.span+3,q,cap);
   ++restored;
 }
 check(actions.eof()&&!actions.bad()&&actions.gcount()==0,"late merged extent");
 check(!close(merged.fd),"merged close");merged.fd=-1;
 cerr<<"raw_agreement merged="<<restored<<"\n";
 cerr<<"copy_guard rows="<<count<<" index_bytes="<<count*stride()<<" tied="<<tied<<" concordant="<<disputed.size()<<" edits="<<changes<<" oversized="<<large<<" high_count="<<over<<" index="<<middle-start<<" group="<<reduce-middle<<" patch="<<now()-reduce<<"\n";
 return 0;
}catch(const exception& e){cerr<<"copy guard failed: "<<e.what()<<"\n";return 1;}
