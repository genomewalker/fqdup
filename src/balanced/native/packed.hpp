#pragma once
#include "anchor.hpp"
#include <vector>
#include <cstring>
#include <stdexcept>
#include <limits>
#include <algorithm>
namespace compact_anchor {
inline void require(bool x){if(!x)throw std::runtime_error("invalid packed anchor stream");}
#include "producer.hpp"
struct Writer {
 ProducerCounts count;
 FILE* idx=nullptr; uint64_t rownum=0,nextmark=0; FILE* out=nullptr; uint64_t previous[3]{}; std::vector<uint8_t> buf;
 static constexpr unsigned block_limit=16384;
 void open(const std::string& path){count.open(path);idx=fopen((path+".ranges").c_str(),"wbx");require(idx);out=fopen(path.c_str(),"wbx");require(out&&fwrite("FQANC001",1,8,out)==8);}
 void put(const AnchorRow* rows,size_t n,uint64_t primary_base){
  while(n){if(rownum>=nextmark){auto pos=ftello(out);require(pos>=8);uint64_t w[]={rownum,uint64_t(pos),previous[0],previous[1],previous[2]};require(fwrite(w,sizeof(w),1,idx)==1);nextmark=rownum+65536;}const unsigned k=std::min<size_t>(n,block_limit);buf.resize(k*50);uint8_t*p=buf.data();
   for(unsigned j=0;j<k;j++){
    const auto&r=rows[j];if(!count.side.empty())count.add(r);require(!(r.k1>>40)&&!(r.k2>>40)&&!r.reserved&&r.primary<=UINT64_MAX-primary_base);
    memcpy(p,&r.k1,5);memcpy(p+5,&r.k2,5);
    uint64_t v[4]={r.raw1,r.raw2,r.primary+primary_base,r.length};uint8_t* overflow=p+18;
    for(unsigned a=0;a<4;a++){uint64_t x=v[a];if(a<3){require(x>=previous[a]);x-=previous[a];previous[a]=v[a];}uint16_t w=x<65535?uint16_t(x):65535;memcpy(p+10+a*2,&w,2);if(w==65535){memcpy(overflow,&x,8);overflow+=8;}}
    p=overflow;
   }
   uint32_t header[2]={k,uint32_t(p-buf.data())};require(fwrite(header,4,2,out)==2&&fwrite(buf.data(),1,header[1],out)==header[1]);rownum+=k;rows+=k;n-=k;
  }
 }
 void close(){count.close();{auto pos=ftello(out);require(pos>=8);uint64_t w[]={rownum,uint64_t(pos),previous[0],previous[1],previous[2]};require(fwrite(w,sizeof(w),1,idx)==1&&fclose(idx)==0);}uint32_t z[2]{};require(fwrite(z,4,2,out)==2&&fclose(out)==0);}
};
template<class Callback> void read(const std::string& path,Callback emit){
 FILE*f=fopen(path.c_str(),"rb");require(f);char magic[8];require(fread(magic,1,8,f)==8&&!memcmp(magic,"FQANC001",8));
 std::vector<uint8_t> buf;uint64_t old[3]{};
 for(;;){uint32_t h[2];require(fread(h,4,2,f)==2);if(!h[0]){require(h[1]==0&&fgetc(f)==EOF&&!ferror(f));break;}
  require(h[0]<=Writer::block_limit&&h[1]>=18*h[0]&&h[1]<=50*h[0]);buf.resize(h[1]);require(fread(buf.data(),1,h[1],f)==h[1]);const uint8_t*p=buf.data(),*end=p+h[1];
  for(unsigned j=0;j<h[0];++j){require(end-p>=18);AnchorRow r{};memcpy(&r.k1,p,5);memcpy(&r.k2,p+5,5);const uint8_t*overflow=p+18;uint64_t v[4];
   for(unsigned a=0;a<4;a++){uint16_t w;memcpy(&w,p+10+2*a,2);v[a]=w;if(w==65535){require(end-overflow>=8);memcpy(&v[a],overflow,8);overflow+=8;require(v[a]>=65535);}if(a<3){require(v[a]<=UINT64_MAX-old[a]);old[a]+=v[a];v[a]=old[a];}}
   require(v[3]<=UINT32_MAX);r.raw1=v[0];r.raw2=v[1];r.primary=v[2];r.length=v[3];emit(r);p=overflow;
  }require(p==end);
 }require(!fclose(f));
}
}
