#include "backing.hpp"
#include <map>
#include <mutex>
#include <unordered_map>
#include <unordered_set>
#include <sstream>
#include <sys/mman.h>
#include <sys/stat.h>
#include <string>
#include <vector>
#include <algorithm>
#include <tuple>
#include <fstream>
#include <iostream>
#include <array>
#include <cstdlib>
#include <fcntl.h>
#include <unistd.h>
#include "packed.hpp"
#include <chrono>
#include <future>
#include <memory>
#include "range.hpp"
using namespace std;
void require(bool v){if(!v)throw runtime_error("invalid input");}
uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;return x^(x>>31);}
struct File{
 int fd;File(const string&p):fd(open(p.c_str(),O_RDONLY)){require(fd>=0);}
 string sequence(uint64_t off,unsigned n){string s(n,' ');require(pread(fd,s.data(),n,off)==n);return s;}
 pair<string,string> raw(uint64_t off){
  string buf;array<char,512> block;
  for(;;){ssize_t n=pread(fd,block.data(),block.size(),off+buf.size());require(n>0);buf.append(block.data(),n);
   if(backing::coded(buf)){
    if(!backing::complete(buf))continue;
    backing::Record decoded;
    auto row=decoded.materialize(buf);
    buf.assign(row.data(),row.size());
   }
   auto h=buf.find('\n'),e=h==string::npos?h:buf.find('\n',h+1);
   if(e!=string::npos){require(buf[0]=='@');return {buf.substr(1,buf.find_first_of(" \t\r\n")-1),buf.substr(h+1,e-h-1)};}}
 }
};
auto key(const AnchorRow&r){return tie(r.k1,r.k2,r.length);}
char rc(char c){switch(c){case 'A':return 'T';case 'T':return 'A';case 'G':return 'C';case 'C':return 'G';default:return 'N';}}
struct FinalWindow {
 int fd;size_t bytes,base=0,size=0;char*data=nullptr;
 explicit FinalWindow(int f):fd(f){struct stat s;require(!fstat(fd,&s));bytes=s.st_size;}
 ~FinalWindow(){if(data)munmap(data,size);}
 const char* at(size_t off,size_t len){
  require(off<=bytes && len<=bytes-off);
  if(!data || off<base || off+len>base+size){
   if(data)require(!munmap(data,size));
   base=off/65536*65536;size=min(bytes-base,max(size_t(1<<20),off+len-base));
   data=(char*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,base);require(data!=MAP_FAILED);
  }
  return data+(off-base);
 }
};
char letter(const AnchorRow&r,unsigned p){
 unsigned k=r.length-1-p;unsigned code=p<20?(r.k1>>(2*(19-p)))&3:3-((r.k2>>(2*(19-k)))&3);
 return "ACGT"[code];
}
bool identical(FinalWindow &w,const AnchorRow&r){
 if(r.length>40)return false;
 const char*actual=w.at(r.primary,r.length);
 for(unsigned p=0;p<r.length;++p)if(actual[p]!=letter(r,p))return false;
 return true;
}
string fetch(File &merged,const AnchorRow&r){
 if(!r.reserved)return merged.sequence(r.primary,r.length);
 string s(r.length,' ');for(unsigned p=0;p<r.length;++p)s[p]=letter(r,p);return s;
}
struct HotFamily {
 string first,second;
 AnchorRow firstrow{},secondrow{};
 unsigned n=0,m=0;bool dead=false;
 // Counts above two have no bearing on whether there is a singleton. Keep
 // the first representative since only the unique dissenting row can emit.
 void observe(const AnchorRow& r,string_view s,unsigned count){
  if(dead)return;
  if(!n || s==first){ if(!n){first.assign(s);firstrow=r;} n=min(2u,n+count); }
  else if(!m || s==second){ if(!m){second.assign(s);secondrow=r;} m=min(2u,m+count); }
  else dead=true;
  dead|= n==2 && m==2;
 }
 void add(const AnchorRow& r,FinalWindow& window){
  if(!dead)observe(r,string_view(window.at(r.primary,r.length),r.length),1);
 }
 void combine(const HotFamily& rhs){
  if(dead)return;
  if(rhs.dead){dead=true;return;}
  if(rhs.n)observe(rhs.firstrow,rhs.first,rhs.n);
  if(rhs.m)observe(rhs.secondrow,rhs.second,rhs.m);
 }
};
using Key=tuple<uint64_t,uint64_t,uint32_t>;
struct KeyHash {
 size_t operator()(const Key& k)const {
   return mix(get<0>(k)^mix(get<1>(k))^mix(get<2>(k)));
 }
};
struct RangeSummary {
 vector<AnchorRow> selected;
 unordered_map<Key,HotFamily,KeyHash> frequent;
 uint64_t processed=0;
};

int main(int argc,char**argv){
 char signal=0;require(argc==4&&::read(0,&signal,1)==1&&signal=='A');string d=argv[1],idx=d+"/anchors.packed";File merged(d+"/merged.fq"),left(argv[2]),right(argv[3]);
 ifstream size(idx,ios::ate|ios::binary);require(bool(size));uint64_t cap=65536;
 ifstream in(idx+".counts",ios::binary);require(bool(in.read((char*)&cap,sizeof cap)) && cap==compact_anchor::ProducerCounts::format);cap=compact_anchor::ProducerCounts::capacity;
 constexpr uint64_t base_view=1ULL<<63;
 unordered_set<uint64_t> affected,selected;
 auto group=[](const AnchorRow& r){return mix(r.k1^mix(r.k2)^mix(r.length));};
 ifstream rescued(d+"/rescues.bin",ios::binary);require(bool(rescued)); AnchorRow ent;while(rescued.read((char*)&ent,sizeof ent)){affected.insert(group(ent));selected.insert(ent.raw1);}require(rescued.eof()&&rescued.gcount()==0);
 auto publish=[&](const AnchorRow& r){return (r.k1&base_view) || !affected.count(group(r)) || selected.count(r.raw1);};
 unsigned ordinal=0;vector<uint8_t> sample(65536);vector<unsigned char> counts(cap/4);auto bucket=[&](const AnchorRow&r){return mix(r.k1^mix(r.k2)^mix(r.length))&(cap-1);};
 map<Key,HotFamily> hot;require(bool(in.read((char*)sample.data(),sample.size())) && bool(in.read((char*)counts.data(),counts.size())) && in.peek()==EOF);
 array<FILE*,32> parts;for(auto&f:parts){f=tmpfile();require(f);}
 uint64_t total=0,candidates=0,emits=0;
 using Mark=compact_anchor::Mark;
 ifstream ranges(idx+".ranges",ios::binary);vector<Mark> marks;Mark mark;
 while(ranges.read(reinterpret_cast<char*>(&mark),sizeof mark))marks.push_back(mark);
 require(ranges.eof()&&ranges.gcount()==0&&!marks.empty()&&marks.front().row==0&&marks.front().offset==8);
 auto start=chrono::steady_clock::now();size_t peakkeys=0;double barrier=0;
 once_flag hold;
 auto finalized=[&](){call_once(hold,[&](){
   const auto t=chrono::steady_clock::now();
   char f;require(::read(0,&f,1)==1&&f=='F');
   barrier=chrono::duration<double>(chrono::steady_clock::now()-t).count();
 });};
 // Cold rows remain in input order. Frequent keys reduce inside each range
 // using only final merged bases. One independent, bounded window per reader.
 auto scan=[&](size_t block){
   RangeSummary batch;
   unique_ptr<FinalWindow> window;
   compact_anchor::readrange(idx,marks[block],marks[block+1],[&](AnchorRow r,uint64_t){
    auto k=bucket(r);
    const bool frequent=sample[k%65536]>=8;
    if(!frequent){
      const auto probe=compact_anchor::ProducerCounts::screen(r);
      if(((counts[probe/4]>>((probe&3u)*2))&3)!=3)return;
    }
    auto visit=[&](){
      if(frequent){
       if(!window){finalized();window=make_unique<FinalWindow>(merged.fd);}
       batch.frequent[key(r)].add(r,*window);
       ++batch.processed;
      }else{
       r.reserved=k%32;batch.selected.push_back(r);
      }
    };
    visit();
    if(affected.count(group(r)) && !selected.count(r.raw1)){r.k1|=base_view;visit();}
   });
   return batch;
 };
 constexpr size_t width=4;array<future<RangeSummary>,width> queue;size_t blocks=marks.size()-1;
 uint64_t reduced=0;
 for(size_t n=0;n<min(width,blocks);++n)queue[n]=async(launch::async,scan,n);
 for(size_t n=0;n<blocks;++n){
   auto batch=queue[n%width].get();
   if(n+width<blocks)queue[n%width]=async(launch::async,scan,n+width);
   reduced+=batch.processed;peakkeys=max(peakkeys,batch.frequent.size());
   for(auto& [keyvalue,summary]:batch.frequent)hot[keyvalue].combine(summary);
   for(auto& r:batch.selected){
     auto part=r.reserved;r.reserved=0;
     require(fwrite(&r,sizeof r,1,parts[part])==1);++total;
   }
 }
 finalized();cerr<<"screen "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" wait "<<barrier<<" reduced "<<reduced<<" peakkeys "<<peakkeys<<'\n';
 vector<unsigned char>().swap(counts);
 auto resolve = [&](FILE* f){
 ostringstream output;uint64_t candidates=0,emits=0;
require(!fflush(f));auto bytes=ftello(f);require(bytes>=0 && bytes%sizeof(AnchorRow)==0);rewind(f);vector<AnchorRow> rows(bytes/sizeof(AnchorRow));require(fread(rows.data(),sizeof(AnchorRow),rows.size(),f)==rows.size());require(!fclose(f));
 sort(rows.begin(),rows.end(),[](auto&a,auto&b){return key(a)<key(b);});

 for(size_t i=0,end;i<rows.size();i=end){
  end=i+1;while(end<rows.size()&&key(rows[i])==key(rows[end]))++end;if(end-i<3)continue;
  string one=merged.sequence(rows[i].primary,rows[i].length),two;size_t c1=1,c2=0,l1=i,l2=i;bool invalid=false;
  for(size_t j=i+1;j<end;++j){auto s=merged.sequence(rows[j].primary,rows[j].length);if(s==one){++c1;l1=j;}else if(!c2||s==two){if(!c2)two=s;++c2;l2=j;}else{invalid=true;break;}if(c1>=2&&c2>=2){invalid=true;break;}}
  if(invalid||!c2||(c1!=1&&c2!=1))continue;
  size_t f=c1==1?l1:l2;const auto&r=rows[f];if(!publish(r))continue;const auto &old=c1==1?one:two,&alt=c1==1?two:one;
  auto [id,x]=left.raw(rows[f].raw1);auto [id2,y]=right.raw(rows[f].raw2);
  string option=old;++candidates;
  for(size_t p=0;p<old.size();++p){size_t k=old.size()-1-p;if((p<x.size()&&x[p]==alt[p])||(k<y.size()&&rc(y[k])==alt[p]))option[p]=alt[p];}
  if(option!=old){++emits;output<<r.primary<<" "<<r.raw1<<" "<<r.raw2<<" "<<id<<" "<<old<<" "<<option<<'\n';}
 }
 return make_tuple(output.str(),candidates,emits);
 };
 constexpr size_t parallel_parts=4;
 using Result=tuple<string,uint64_t,uint64_t>;
 array<future<Result>,parallel_parts> workers;
 auto push=[&](size_t i){workers[i%parallel_parts]=async(launch::async,resolve,parts[i]);};
 for(size_t i=0;i<parallel_parts;++i)push(i);
 for(size_t i=0;i<parts.size();++i){
  auto [out,n,m]=workers[i%parallel_parts].get();
  if(i+parallel_parts<parts.size())push(i+parallel_parts);
  cout<<out;candidates+=n;emits+=m;
 }
 for(auto& [k,g]:hot){if(g.dead || !g.m || g.n+g.m<3)continue;const auto&r=g.n==1?g.firstrow:g.secondrow;if(!publish(r))continue;const auto&old=g.n==1?g.first:g.second,&alt=g.n==1?g.second:g.first;auto [id,x]=left.raw(r.raw1);auto y=right.raw(r.raw2).second;string option=old;++candidates;for(size_t p=0;p<old.size();++p){size_t j=old.size()-1-p;if((p<x.size()&&x[p]==alt[p])||(j<y.size()&&rc(y[j])==alt[p]))option[p]=alt[p];}if(option!=old){++emits;cout<<r.primary<<" "<<r.raw1<<" "<<r.raw2<<" "<<id<<" "<<old<<" "<<option<<'\n';}}
 cerr<<hot.size()<<" "<<total<<' '<<candidates<<' '<<emits<<'\n';
}
