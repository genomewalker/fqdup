#include "packed.hpp"
#include <tuple>
using Key=pair<uint64_t,uint64_t>;
using Off=pair<uint64_t,uint64_t>;
struct Family{vector<Off> raw,emitted;};
struct Answer{string id;uint64_t outputOffset;int len,j,k,q;char base;int mate,n;};
Row fetch(Reader& r,uint64_t off){r.f.clear();r.f.seekg(off);r.next();check(!r.r.id.empty(),"offset");return r.r;}
struct RawRecord{
 std::array<char,512> small;std::string big;backing::Record saved;
 RawView load(int fd,uint64_t offset){
  char* buf=small.data();size_t size=small.size();
  for(;;){ssize_t n=pread(fd,buf,size,offset);check(n>0,"read raw donor");
   string_view raw(buf,size_t(n));
   if(!backing::coded(raw)||backing::complete(raw)){
    auto v=decode(saved.materialize(raw));if(!v.id.empty())return v;
   }
   check(size_t(n)==size&&size<=(SIZE_MAX/2),"incomplete raw donor");big.resize(size*2);buf=big.data();size=big.size();}
 }
};
int main(int argc,char**argv){

 if(argc!=2)return 2;string d=argv[1],out=d+"/out/";
 map<Key,Family> fam;map<Off,int> lengths;map<Off,Off> self;map<pair<string,string>,Family> ambiguous;
 Reader ua(out+"r1.fq"),ub(out+"r2.fq");
 auto rows=[&](string name,auto visit){ifstream in(out+name,ios::binary);check(bool(in),name);array<uint64_t,2> v;while(in.read((char*)v.data(),16))visit(v[0],v[1]);check(in.eof()&&in.gcount()==0,name);};
 using Clock=std::chrono::steady_clock;auto now=[](){return std::chrono::duration<double>(Clock::now().time_since_epoch()).count();};double start=now(),ready=0,refs=0,anchors=0;uint64_t biggest=0,large=0;set<Off> candidates;
 rows("vote.refs",[&](auto a,auto b){candidates.emplace(a,b);});
 array<vector<uint64_t>,2> dirty;
 rows("vote.dirty",[&](auto s,auto pos){check(s==2||s==3,"dirty slot");dirty[s-2].push_back(pos);});
 if(!dirty[0].empty()||!dirty[1].empty()){
  vector<Off> extra;rows("extra.refs",[&](auto a,auto b){extra.emplace_back(a,b);});
  for(auto& d:dirty)sort(d.begin(),d.end());
  size_t e=0;array<size_t,2> cursor{};Off previous{};bool seen=false;
  auto visit=[&](Off next){
   if(seen)check(previous.first<next.first&&previous.second<next.second,"offset order");
   for(unsigned m=0;m<2;++m){uint64_t top=m?next.second:next.first;
    while(cursor[m]<dirty[m].size()&&dirty[m][cursor[m]]<top){check(seen,"dirty offset");candidates.insert(previous);++cursor[m];}}
   previous=next;seen=true;
  };
  ifstream f(out+"unmerged.refs",ios::binary);array<uint64_t,6> r;
  while(f.read((char*)r.data(),48)){Off off{r[4],r[5]};while(e<extra.size()&&extra[e].first<off.first)visit(extra[e++]);visit(off);}
  check(f.eof()&&f.gcount()==0,"refs eof");while(e<extra.size())visit(extra[e++]);
  if(cursor[0]<dirty[0].size()||cursor[1]<dirty[1].size()){check(seen,"dirty tail");candidates.insert(previous);}
 }
 for(auto off:candidates){Row x=fetch(ua,off.first),y=fetch(ub,off.second);check(x.id==y.id,"target");if(min(x.s.size(),y.s.size())<20)continue;
 int len=geometry(x,y);if(!len)continue;
 for(int j=len-y.s.size();j<int(x.s.size());++j){int k=len-1-j;if(min(x.q[j],y.q[k])-33<20||x.s[j]==rc(y.s[k]))continue;
 auto encode=[](const string&s){uint64_t w=0;for(int i=0;i<20;++i){auto n=string_view("ACGT").find(s[i]);if(n>=4)return UINT64_MAX;w=w*4+n;}return w;};
 Key key{encode(x.s),encode(y.s)};if(key.first==UINT64_MAX||key.second==UINT64_MAX)ambiguous[{x.s.substr(0,20),y.s.substr(0,20)}].emitted.push_back(off);else fam[key].emitted.push_back(off);lengths[off]=len;break;}
 }
 ready=now();array<uint64_t,4096> filter{};auto bucket=[](uint64_t a,uint64_t b){uint64_t h=(a*0x9e3779b97f4a7c15ull)^b;h^=h>>30;h*=0xbf58476d1ce4e5b9ull;return h^(h>>27);};for(auto& [k,f]:fam){auto h=bucket(k.first,k.second);filter[h&4095]|=uint64_t(1)<<(h>>58);}
 ifstream in(out+"unmerged.refs",ios::binary);check(bool(in),"refs");
 array<uint64_t,6> r;
#include "refs.inc"
 anchors=now();Reader x(d+"/in1.fq"),y(d+"/in2.fq"),a(out+"r1.fq"),b(out+"r2.fq");
 array<fstream,2> writers{fstream(out+"r1.fq",ios::in|ios::out|ios::binary),fstream(out+"r2.fq",ios::in|ios::out|ios::binary)};vector<Answer> answers;size_t rawReads=0,pairs=0;
 Window left(d+"/in1.fq"),right(d+"/in2.fq");
 size_t uniqueSites=0,queries=0;
 auto resolve=[&](const Key& anchor,const Family& f){if(f.raw.size()<3)return;
 struct Query{Off off;string id;int j,k,len,q;char v,w;uint64_t address[2],quality[2];int own=-1;};
 using Site=pair<int,int>;
 vector<Query> pending;map<Site,array<int,4>> counts;map<Off,vector<size_t>> ownQueries;
 auto encode=[](string_view s){uint64_t v=0;for(char c:s.substr(0,20)){auto n=string_view("ACGT").find(c);if(n>=4)return UINT64_MAX;v=v*4+n;}return v;};
 for(auto off:f.emitted){Member t{fetch(a,off.first),fetch(b,off.second)};++pairs;check(t.a.id==t.b.id,"mate id");check(Key(encode(t.a.s),encode(t.b.s))==anchor,"focal key");
 int len=lengths.at(off);for(int j=len-t.b.s.size();j<int(t.a.s.size());++j){int k=len-1-j;char v=t.a.s[j],w=rc(t.b.s[k]);int q=min(t.a.q[j],t.b.q[k])-33;if(v==w||q<20)continue;
 Query row{off,t.a.id,j,k,len,q,v,w,{off.first+t.a.h.size()+1+j,off.second+t.b.h.size()+1+k},{}};
 row.quality[0]=row.address[0]+t.a.s.size()+3;row.quality[1]=row.address[1]+t.b.s.size()+3;
 auto it=self.find(off);if(it!=self.end())ownQueries[it->second].push_back(pending.size());pending.push_back(move(row));counts[{j,k}];}}
 if(pending.empty())return;uniqueSites+=counts.size();queries+=pending.size();
 biggest=max<uint64_t>(biggest,f.raw.size());large+=(f.raw.size()>=2048);
if(f.raw.size()>=2048){
 vector<Site> sites;for(auto&sc:counts)sites.push_back(sc.first);
 struct Partial {vector<array<int,4>> n;vector<pair<size_t,int>> own;};
 auto part=[&](size_t begin,size_t end){
 RawRecord leftRecord,rightRecord;Partial tally;tally.n.resize(sites.size());
 for(size_t h=begin;h<end;h++){auto off=f.raw[h];auto l=leftRecord.load(left.fd,off.first),r=rightRecord.load(right.fd,off.second);
 check(l.id==r.id&&Key(encode(l.seq),encode(r.seq))==anchor,"donor");
 auto allele=[&](int j,int k)->int{
 if(j>=int(l.seq.size())||k>=int(r.seq.size())||min(l.qual[j],r.qual[k])-33<20||l.seq[j]!=rc(r.seq[k]))return -1;
 auto n=string_view("ACGT").find(l.seq[j]);return n<4?int(n):-1;};
 for(size_t h=0;h<sites.size();h++){auto [j,k]=sites[h];int n=allele(j,k);if(n>=0)++tally.n[h][n];}
 const auto& ownMap=ownQueries;auto it=ownMap.find(off);if(it!=ownMap.end())for(auto i:it->second)tally.own.emplace_back(i,allele(pending[i].j,pending[i].k));
 }return tally;};
 auto combine=[&](const Partial&t){for(size_t h=0;h<sites.size();h++){auto&c=counts.at(sites[h]);for(int n=0;n<4;n++)c[n]+=t.n[h][n];}for(auto [i,n]:t.own)pending[i].own=n;};
 const size_t num=min<size_t>(8,max<size_t>(1,f.raw.size()/1024));
 if(num==1)combine(part(0,f.raw.size()));else{
 vector<future<Partial>> tasks;for(size_t w=1;w<num;w++)tasks.emplace_back(async(launch::async,part,w*f.raw.size()/num,(w+1)*f.raw.size()/num));
 combine(part(0,f.raw.size()/num));for(auto& t:tasks)combine(t.get());}
 rawReads+=f.raw.size();
}else{
 for(auto raw:f.raw){Row l,r;RawView lv,rv;
 #ifdef WINDOWED
 lv=decode(left.record(raw.first));rv=decode(right.record(raw.second));
 #endif
 if(lv.id.empty()){l=fetch(x,raw.first);lv={l.s,l.q,l.id};}if(rv.id.empty()){r=fetch(y,raw.second);rv={r.s,r.q,r.id};}
 check(lv.id==rv.id&&Key(encode(lv.seq),encode(rv.seq))==anchor,"donor");++rawReads;
 auto allele=[&](int j,int k)->int{if(j>=int(lv.seq.size())||k>=int(rv.seq.size())||min(lv.qual[j],rv.qual[k])-33<20||lv.seq[j]!=rc(rv.seq[k]))return -1;auto n=string_view("ACGT").find(lv.seq[j]);return n<4?int(n):-1;};
 for(auto&[s,c]:counts){int n=allele(s.first,s.second);if(n>=0)++c[n];}
 auto own=ownQueries.find(raw);if(own!=ownQueries.end())for(auto i:own->second){auto& row=pending[i];row.own=allele(row.j,row.k);}
 }
}
 for(auto& row:pending){auto c=counts.at({row.j,row.k});if(row.own>=0)--c[row.own];
 int n=0,types=0;char vote=0;for(int i=0;i<4;++i)if(c[i]){vote="ACGT"[i];n=c[i];++types;}
 if(types!=1||n<2||(vote!=row.v&&vote!=row.w))continue;
 int m=vote==row.v?1:0;answers.push_back({row.id,row.off.first,row.len,row.j,row.k,row.q,vote,m+1,n});auto& wr=writers[m];wr.seekp(row.address[m]);wr.put(m?rc(vote):vote);wr.seekp(row.quality[m]);wr.put(char(53));check(bool(wr),"patch");
 }};
 for(auto& [k,f]:fam)resolve(k,f);
 if(!ambiguous.empty()){
 ifstream rare(out+"exception.refs",ios::binary);array<uint64_t,9> z;while(rare.read((char*)z.data(),72)){auto p=(char*)(z.data()+4);auto it=ambiguous.find({string(p,20),string(p+20,20)});if(it!=ambiguous.end())it->second.raw.emplace_back(z[0],z[1]);Off em{z[2],z[3]};if(lengths.count(em))self[em]={z[0],z[1]};}check(rare.eof()&&rare.gcount()==0,"rare eof");
 for(auto& [key,f]:ambiguous){
 auto encode=[](const string&s){uint64_t v=0;for(char c:s){auto n=string_view("ACGT").find(c);if(n>=4)return UINT64_MAX;v=v*4+n;}return v;};resolve({encode(key.first),encode(key.second)},f);}
 }
 sort(answers.begin(),answers.end(),[](auto&a,auto&b){return tie(a.outputOffset,a.j)<tie(b.outputOffset,b.j);});
 for(auto &a:answers)cout<<a.id<<' '<<a.len<<' '<<a.j<<' '<<a.k<<' '<<a.q<<' '<<a.base<<' '<<a.mate<<' '<<a.n<<" "<<a.outputOffset<<"\n";
 for(auto& f:writers){f.close();check(bool(f),"patch close");}cerr<<"stages "<<ready-start<<" "<<refs-ready<<" "<<anchors-refs<<" "<<now()-anchors<<" largest "<<biggest<<" large "<<large<<"\n";cerr<<uniqueSites<<" "<<queries<<" "<<pairs<<" "<<rawReads<<"\n";
}
