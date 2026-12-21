#include "physical_rows.hpp"
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <random>
using namespace fqdup_storage;
static void check(bool b,const char* n){
  if(!b)throw std::runtime_error(n);
}
static bool equal(const LengthMetadata& a,const LengthMetadata& b){
  return a.rows==b.rows&&a.total==b.total&&a.length==b.length&&a.fixed==b.fixed&&a.lengths==b.lengths&&a.anchors==b.anchors&&a.escapes==b.escapes;
}
static bool plus(u64 a,u64 b,u64& out){
  if(b>~u64(0)-a)return false;
  out=a+b;
  return true;
}
static void rejected(const LengthMetadata& e){
  bool bad=false;
  try{
    auto table=PhysicalRows::from_metadata(e);
    (void)table;
  }
  catch(const std::exception&){
    bad=true;
  }
  check(bad,"CHECK_MALFORMED_IMPORT");
}
static void compare(const PhysicalRows& t,const std::vector<u64>& values){
  u64 sum=0;
  check(t.size()==values.size(),"CHECK_FUZZ_SIZE");
  for(std::size_t i=0;i<values.size();++i){
    auto x=t.range(i);
    check(x.start==sum&&x.length==values[i],"CHECK_FUZZ_ADDRESS");
    check(plus(sum,values[i],sum),"CHECK_ORACLE_OVERFLOW");
    check(x.next_start==sum,"CHECK_FUZZ_NEXT");
  }
  check(t.symbols()==sum&&t.start(values.size())==sum,"CHECK_FUZZ_TERMINAL");
}
int main(){
  try{
    std::mt19937_64 rng(0xC04A20261025ULL);
    std::uint64_t malformed=0,addresses=0;
    const std::array<u64,9> choices{
      0,1,31,32,65534,65535,65536,131072,~u64(0)
    };
    for(unsigned trial=0;trial<2048;++trial){
      PhysicalRows table;
      std::vector<u64> values;
      u64 sum=0;
      const auto count=rng()%260;
      for(std::size_t row=0;row<count;++row){
        const u64 value=choices[rng()%choices.size()];
        u64 next=0;
        auto before=table.metadata();
        if(!plus(sum,value,next)){
          bool threw=false;
          try{
            table.append(value);
          }
          catch(const std::overflow_error&){
            threw=true;
          }
          check(threw&&equal(before,table.metadata()),"CHECK_FUZZ_OVERFLOW_STATE");
          break;
        }
        table.append(value);
        values.push_back(value);
        sum=next;
      }
      compare(table,values);
      addresses+=values.size();
      auto encoded=table.metadata();
      auto imported=PhysicalRows::from_metadata(encoded);
      compare(imported,values);
      check(equal(encoded,imported.metadata()),"CHECK_METADATA_ROUNDTRIP");
      if(!encoded.fixed){
        for(unsigned field=0;field<3;++field){
          const auto size=field==0?encoded.lengths.size():field==1?encoded.anchors.size():encoded.escapes.size();
          for(std::size_t prefix=0;prefix<size;++prefix){
            auto broken=encoded;
            if(field==0)broken.lengths.resize(prefix);
            else if(field==1)broken.anchors.resize(prefix);
            else broken.escapes.resize(prefix);
            rejected(broken);
            ++malformed;
          }
        }
        if(!encoded.anchors.empty()){
          auto broken=encoded;
          broken.anchors.back()^=1;
          rejected(broken);
          ++malformed;
        }
        if(!encoded.escapes.empty()){
          auto broken=encoded;
          broken.escapes.push_back(broken.escapes.back());
          rejected(broken);
          ++malformed;
          broken=encoded;
          broken.escapes[0].second=65535;
          rejected(broken);
          ++malformed;
        }
      }
      // Each random join is compared with literal concatenation, including self-join.
      if(sum<=~u64(0)/2){
        auto copy=table;
        copy.join(copy);
        auto doubled=values;
        doubled.insert(doubled.end(),values.begin(),values.end());
        compare(copy,doubled);
      }
    }
    // Full validation must reject shape before attempting any row-array allocation.
    LengthMetadata bad;
    bad.fixed=false;
    bad.rows=~u64(0);
    fqdup_storage::length_test::allocation_budget=0;
    bool no_allocation=false;
    try{
      auto t=PhysicalRows::from_metadata(bad);
      (void)t;
    }
    catch(const std::invalid_argument&){
      no_allocation=true;
    }
    fqdup_storage::length_test::allocation_budget=-1;
    check(no_allocation,"CHECK_IMPORT_BOUNDED_ALLOCATION");
    LengthMetadata structural;
    structural.rows=~u64(0);
    structural.length=1;
    structural.total=~u64(0);
    fqdup_storage::length_test::allocation_budget=0;
    auto huge=PhysicalRows::from_metadata(structural);
    fqdup_storage::length_test::allocation_budget=-1;
    check(huge.allocated_row_bytes()==0&&huge.start(~u64(0))==~u64(0),"CHECK_STRUCTURAL_HUGE_UNIFORM");
    std::uint64_t prefixes=0;
    std::array<unsigned,4> operations{
    };
    auto run=[&](unsigned length){
      ++prefixes;
      PhysicalRows table;
      std::vector<u64> values;
      compare(table,values);
      for(unsigned i=0;i<length;++i){
        switch(operations[i]){
          case 0:table.append(0);
          values.push_back(0);
          break;
          case 1:table.append(1);
          values.push_back(1);
          break;
          case 2:{
            PhysicalRows source;
            for(unsigned j=0;j<16;++j)source.append(0);
            table.join(source);
            values.insert(values.end(),16,0);
            break;
          }
          case 3:{
            PhysicalRows source;
            source.append(65536);
            source.append(0);
            table.join(source);
            values.push_back(65536);
            values.push_back(0);
            break;
          }
          case 4:{
            table.join(table);
            auto old=values;
            values.insert(values.end(),old.begin(),old.end());
            break;
          }
        }
        compare(table,values);
      }
    };
    auto walk=[&](auto&& self,unsigned depth)->void{
      run(depth);
      if(depth==operations.size())return;
      for(unsigned op=0;op<5;++op){
        operations[depth]=op;
        self(self,depth+1);
      }
    };
    walk(walk,0);
    check(prefixes==781,"CHECK_OPERATION_SEQUENCE_BOUND");
    std::cout<<"C04_NATIVE_FUZZ_PASS seed=0xC04A20261025 trials=2048 max_random_rows=259 addresses="<<addresses<<" malformed="<<malformed<<" operation_depth=4 prefixes="<<prefixes<<'\n';
    return 0;
  }
  catch(const std::exception& e){
    fqdup_storage::length_test::allocation_budget=-1;
    std::cerr<<e.what()<<'\n';
    return 1;
  }
}
