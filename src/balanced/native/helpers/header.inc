#include "backing.hpp"
#include <algorithm>
#include <array>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <stdexcept>
using namespace std;
void check(bool v,string what){if(!v)throw runtime_error(what);}
struct Row{string h,s,q,id;};
struct Reader{
 ifstream f;Row r;
 explicit Reader(string p):f(p){check(bool(f),p);}
 void next(){
 if(f.peek()==0){
  char wire[backing::max_physical];
  f.read(wire,3);check(bool(f),"backing header");
  auto length=backing::bytes(string_view(wire,3));
  f.read(wire+3,length-3);check(bool(f),"backing body");
  backing::Record record;
  const auto row=record.materialize({wire,length});
  const size_t n=static_cast<unsigned char>(wire[static_cast<unsigned char>(wire[1])<2?3:2]);
  const size_t h=row.size()-2*n-5;

  r.h.assign(row.data(),h);
  r.s.assign(row.data()+h+1,n);
  r.q.assign(row.data()+h+n+4,n);
 }else{
 string plus;if(!getline(f,r.h)){r.id.clear();return;}check(getline(f,r.s)&&getline(f,plus)&&getline(f,r.q)&&plus=="+"&&r.s.size()==r.q.size()&&r.h.front()=='@',"FASTQ");
 }
 r.id=r.h.substr(1,r.h.find_first_of(" \t")-1);if(r.id.size()>2&&(r.id.ends_with("/1")||r.id.ends_with("/2")))r.id.resize(r.id.size()-2);}
};
char rc(char b){switch(b){case 'A':return 'T';case 'T':return 'A';case 'C':return 'G';case 'G':return 'C';default:return b;}}
struct Member {Row a,b;};
int geometry(const Row&a,const Row&b){
 int unique=0;
 for(int len=max(a.s.size(),b.s.size());len<=int(a.s.size()+b.s.size())-10;++len){
  int overlap=a.s.size()+b.s.size()-len,limit=max(2,overlap/10),mm=0;
  for(int j=len-b.s.size();j<int(a.s.size())&&mm<=limit;++j)mm+=a.s[j]!=rc(b.s[len-1-j]);
  if(mm<=limit){if(unique)return 0;unique=len;}
 }
 return unique;
}
