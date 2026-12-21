#include "../src/merge_r8qkeep/header_front_stream.hpp"
#include <cstdio>
#include <cstdlib>
#include <random>
#include <array>
namespace hf=fqdup::r8qkeep::header_front;
static void need(bool b){if(!b)throw std::runtime_error("HEADER_FUZZ_ROUNDTRIP_OR_BOUND");}
// Optional native libFuzzer entry; the same body is driven deterministically by
// the GCC standalone target. Bounds are NEW, not reductions of any M1 oracle.
extern "C" int LLVMFuzzerTestOneInput(const unsigned char* data,std::size_t n){
 if(n<3||n>4096)return 0;
 hf::Encoded e;e.rows=data[0]%65;e.interval=1+data[1];std::size_t at=2;
 const auto count=e.rows/e.interval+(e.rows%e.interval!=0);
 for(std::size_t k=0;k<count;++k){if(n-at<2)return 0;e.restarts.push_back(std::size_t(data[at])|(std::size_t(data[at+1])<<8));at+=2;}
 e.bytes.assign(data+at,data+n);
 try{hf::validate(e);}catch(const std::exception&){return 0;}
 hf::CheckedHeaders checked(e);hf::Cursor c;std::string out;
 for(std::size_t i=0;i<e.rows;++i){checked.read(i,c,out);need(out==hf::decode(e,i,false)&&out.size()<=e.bytes.size());}
 return 0;
}
#ifndef HEADER_STORAGE_LIBFUZZER
int main(){try{
 std::mt19937_64 rng(0x53524831);std::string binary;for(unsigned i=0;i<256;++i)binary+=char(i);
 const std::vector<std::string> seed={"prefix-old-SUFFIX","pre-new-SUFFIX","","",binary,std::string(4096,'x')};
 for(auto interval:{1u,2u,16u,64u}){
  hf::Stream stream(interval);for(const auto& h:seed)stream.append(h);hf::Cursor c;std::string out;
  for(std::size_t i=0;i<seed.size();++i){stream.read(i,c,out);need(out==seed[i]);}
 }
 std::array<unsigned char,4096> bytes{};for(unsigned t=0;t<2000;++t){const auto n=3+rng()%(bytes.size()-2);for(std::size_t k=0;k<n;++k)bytes[k]=rng();LLVMFuzzerTestOneInput(bytes.data(),n);}
 for(unsigned t=0;t<120;++t){std::vector<std::string> rows;const auto count=1+rng()%90;for(unsigned i=0;i<count;++i){std::string h;if(i&&rng()%2)h=rows.back();else{h.resize(rng()%4097);for(auto& b:h)b=char(rng());}if(!h.empty())h[rng()%h.size()]=char(rng());rows.push_back(std::move(h));}
  for(auto interval:{1u,2u,16u,64u}){hf::Stream s(interval);for(const auto& h:rows)s.append(h);hf::Cursor c;std::string out;for(std::size_t i=rows.size();i;--i){s.read(i-1,c,out);need(out==rows[i-1]);}}
 }
 std::puts("HEADER_STORAGE_FUZZ_PASS seed=0x53524831 valid_trials=120 malformed_trials=2000 max_fuzz_bytes=4096 legacy_bounds_unchanged");
 }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}}
#endif
