#include "backing.hpp"
#include <map>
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
struct Exceptional {
 string seq,id;
 uint64_t a,b,primary;
};
int main(int argc,char**argv){
 require(argc==4);string d=argv[1];File left(argv[2]),right(argv[3]),merged(d+"/merged.fq");
 map<pair<string,uint32_t>,vector<Exceptional>> groups;size_t rows=0,proposals=0;
 compact_anchor::read(d+"/exception.packed",[&](const AnchorRow&r){
  auto [id,a]=left.raw(r.raw1);auto [id2,b]=right.raw(r.raw2);
  string k=a.substr(0,20)+b.substr(0,20);
  require(k.size()<40 || k.find_first_not_of("ACGT")!=string::npos);
  groups[{char(std::min<size_t>(20,a.size()))+k,r.length}].push_back({merged.sequence(r.primary,r.length),id,r.raw1,r.raw2,r.primary});++rows;
 });
 for(auto &entry:groups){
  const auto &v=entry.second;if(v.size()<3)continue;
  map<string,size_t> counts;for(auto&r:v)++counts[r.seq];if(counts.size()!=2)continue;
  for(auto&r:v){if(counts.at(r.seq)!=1)continue;
   string alt=counts.begin()->first==r.seq?counts.rbegin()->first:counts.begin()->first;
   require(counts.at(alt)>=2);
   auto a=left.raw(r.a).second,b=right.raw(r.b).second;string option=r.seq;
   for(size_t p=0;p<alt.size();++p){size_t k=alt.size()-1-p;if((p<a.size()&&a[p]==alt[p])||(k<b.size()&&rc(b[k])==alt[p]))option[p]=alt[p];}
   if(option!=r.seq){cout<<r.primary<<" "<<r.a<<" "<<r.b<<" "<<r.id<<" "<<r.seq<<" "<<option<<'\n';++proposals;}
  }
 }
 cerr<<rows<<' '<<groups.size()<<' '<<proposals<<'\n';
}
