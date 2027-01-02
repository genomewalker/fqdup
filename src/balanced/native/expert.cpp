#include "native.hpp"
#include "repair.hpp"
#include <sstream>
#include <string_view>
using namespace fqdup::r8qkeep;
using SV=std::string_view;
// Disputed long inserts only. Zero observations in both folds selects
// the older router's raw Phred model, without a prior fitted to this input.
bool second_geometry_agrees(SV id,SV s1,SV q1,SV s2,SV q2,SV adapter2,size_t insert){
 static const RepairPipeline router=[](){
  std::ostringstream s;s<<"FQDUP_PAIR_MIXTURE_V1 64\n";
  for(int fold=0;fold<2;fold++){s<<fold<<" 0";for(int i=0;i<66;i++)s<<" 0";s<<'\n';}
  return RepairPipeline(s.str(),s.str());
 }();
 NativeSettings settings;settings.adapter2=std::string(adapter2);
 settings.library_type=adapter2=="GGAAGAGCGTCGTGTAGGGAAAGAGTGTA"?"ss":"ds";
 std::vector<FamilyPair> pair(1);
 pair[0].id=id;auto h="@"+pair[0].id;
 pair[0].r[0]={h,pair[0].id,std::string(s1),std::string(q1)};
 pair[0].r[1]={h,pair[0].id,std::string(s2),std::string(q2)};
 auto result=merge_native_range(pair,0,1,settings);
 const auto& row=result.records.at(0);
 if(row.outcome!="merged"||row.first.seq.size()!=insert)return false;
 return !router.route_records(result.records,false,0,nullptr,false,.316).routed.at(0);
}
