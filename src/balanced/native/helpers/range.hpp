namespace compact_anchor { struct Mark{uint64_t row,offset,raw1,raw2,primary;};
template<class Callback> void readrange(const std::string& path,const Mark& first,const Mark& last,Callback emit){
 FILE*f=fopen(path.c_str(),"rb");compact_anchor::require(f);char magic[8];compact_anchor::require(fread(magic,1,8,f)==8&&!memcmp(magic,"FQANC001",8));
 std::vector<uint8_t> buf;uint64_t old[3]={first.raw1,first.raw2,first.primary},row=first.row;compact_anchor::require(!fseeko(f,first.offset,SEEK_SET));
 while(row<last.row){uint32_t h[2];compact_anchor::require(fread(h,4,2,f)==2);compact_anchor::require(h[0]>0);
  compact_anchor::require(h[0]<=Writer::block_limit&&h[1]>=18*h[0]&&h[1]<=50*h[0]);buf.resize(h[1]);compact_anchor::require(fread(buf.data(),1,h[1],f)==h[1]);const uint8_t*p=buf.data(),*end=p+h[1];
  for(unsigned j=0;j<h[0];++j){compact_anchor::require(end-p>=18);AnchorRow r{};memcpy(&r.k1,p,5);memcpy(&r.k2,p+5,5);const uint8_t*overflow=p+18;uint64_t v[4];
   for(unsigned a=0;a<4;a++){uint16_t w;memcpy(&w,p+10+2*a,2);v[a]=w;if(w==65535){compact_anchor::require(end-overflow>=8);memcpy(&v[a],overflow,8);overflow+=8;compact_anchor::require(v[a]>=65535);}if(a<3){compact_anchor::require(v[a]<=UINT64_MAX-old[a]);old[a]+=v[a];v[a]=old[a];}}
   compact_anchor::require(v[3]<=UINT32_MAX);r.raw1=v[0];r.raw2=v[1];r.primary=v[2];r.length=v[3];emit(r,row++);p=overflow;
  }compact_anchor::require(p==end);
 }compact_anchor::require(row==last.row&&ftello(f)==int64_t(last.offset)&&old[0]==last.raw1&&old[1]==last.raw2&&old[2]==last.primary);compact_anchor::require(!fclose(f));
}
}
