#pragma GCC diagnostic push
#pragma GCC diagnostic warning "-Wmisleading-indentation"
#include "../src/merge_r8qkeep/compact_store.hpp"
#pragma GCC diagnostic pop
#include <iostream>
#include <random>
#include <sstream>
using namespace fqdup::r8qkeep;
static void require(bool b,const char* what){if(!b)throw std::runtime_error(what);}
static void same(const FamilyPair& a,const FamilyPair& b){
 require(a.id==b.id,"pair id");for(unsigned m=0;m<2;++m){
  require(a.r[m].h==b.r[m].h,"header bytes");require(a.r[m].id==b.r[m].id,"mate id");
  require(a.r[m].s==b.r[m].s,"sequence bytes");require(a.r[m].q==b.r[m].q,"quality bytes");
 }
}
static FamilyPair pair_at(unsigned i,std::size_t n,std::mt19937& rng,bool vary=false){
 FamilyPair p;p.id="instrument:run:flowcell:lane:tile:coordinate:"+std::to_string(i);
 std::string comment;for(unsigned j=0;j<(i%29==0?4096:70);++j)comment+=char(rng());
 const char* bases="ACGTNRYacgtn";
 for(unsigned m=0;m<2;++m){auto& r=p.r[m];r.id=p.id;
  r.h="@"+p.id+"/"+char('1'+m)+" "+comment+":shared-instrument-tail";
  for(std::size_t j=0;j<n+(n&&m&&vary?i%3:0);++j){r.s+=bases[rng()%12];r.q+=char(rng());}
 }return p;
}
static void all_rows(const CompactPairStore& store,const std::vector<FamilyPair>& expected,const std::vector<std::size_t>& order){
 require(store.size()==order.size(),"row count");CompactPairStore::Decoder cursor;FamilyPair p;
 for(std::size_t k=0;k<order.size();++k){store.read(k,p,cursor);same(p,expected[order[k]]);}
 for(std::size_t k=order.size();k>0;--k){store.read(k-1,p,cursor);same(p,expected[order[k-1]]);}
 std::mt19937 rng(0x520123);for(unsigned j=0;j<2048&&!order.empty();++j){const auto k=rng()%order.size();store.read(k,p,cursor);same(p,expected[order[k]]);}
}
struct Edit {std::size_t pair;unsigned mate;std::size_t position;char base,quality;};
int main(){try{
 std::mt19937 rng(0x52c0104);WorkerPool pool(8);
 for(unsigned mode=0;mode<3;++mode){
  CompactPairStore store;std::vector<FamilyPair> expected;std::vector<std::uint64_t> starts{0};
  for(unsigned i=0;i<128;++i){std::size_t n=mode==0?101:mode==1?0:rng()%513;
   if(mode==2&&i==31)n=65535;
   if(mode==2&&i==32)n=65536;
   auto p=pair_at(127-i,n,rng,mode==2);for(unsigned m=0;m<2;++m)starts.push_back(starts.back()+p.r[m].s.size());
   store.append(p.r[0],p.r[1]);expected.push_back(std::move(p));
  }
  require(store.symbols()==starts.back(),"symbol count");
  std::vector<std::size_t> order(expected.size());std::iota(order.begin(),order.end(),0);
  all_rows(store,expected,order);
  CompactPairStore other;auto single=pair_at(999,23,rng);other.append(single.r[0],single.r[1]);
  CompactPairStore::Decoder reused;FamilyPair got;store.read(5,got,reused);same(got,expected[5]);
#ifdef TASK52_BASELINE_CONTROL
  reused={}; // The frozen parent's cursor must be rebound by its caller.
#endif
  other.read(0,got,reused);same(got,single);
#ifdef TASK52_BASELINE_CONTROL
  reused={};
#endif
  store.read(9,got,reused);same(got,expected[9]);
  std::stable_sort(order.begin(),order.end(),[&](auto a,auto b){return expected[a].id<expected[b].id;});
  require(store.canonicalize(&pool,8),"canonical unique");all_rows(store,expected,order);
  std::vector<Edit> edits;
  for(std::size_t i=0;i<order.size();++i)for(unsigned m=0;m<2;++m){auto& r=expected[order[i]].r[m];if(r.s.empty())continue;
   for(const auto pos:{std::size_t(0),r.s.size()-1}){
    require(store.edit_address(i,m,pos)==starts[2*order[i]+m]+pos,"physical edit address");
    edits.push_back({i,m,pos,'N',char(254)});r.s[pos]='N';r.q[pos]=char(254);
    edits.push_back({i,m,pos,'A',char(1)});r.s[pos]='A';r.q[pos]=char(1);
   }
  }
  store.apply_edits(std::move(edits),&pool,8);all_rows(store,expected,order);
 }
 // Join before canonicalization, keeping the legacy32-physical-row contract.
 CompactPairStore joined;std::vector<FamilyPair> expected;
 for(unsigned chunk=0;chunk<5;++chunk){CompactPairStore part;
  for(unsigned i=0;i<16;++i){auto p=pair_at(chunk*16+i,(chunk%2)?101:(i%4?0:65536),rng,chunk%2==0);part.append(p.r[0],p.r[1]);expected.push_back(std::move(p));}
  joined.append_store(part);
 }
 std::vector<std::size_t> order(expected.size());std::iota(order.begin(),order.end(),0);all_rows(joined,expected,order);
 CompactPairStore empty;joined.append_store(empty);all_rows(joined,expected,order);
 std::cout<<"STORAGE_STORE_FIELDS_CANONICAL_ADDRESSES_JOINS_PASS seed=0x52c0104 modes=fixed,zero,mixed lengths=0..65536\n";
 return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
