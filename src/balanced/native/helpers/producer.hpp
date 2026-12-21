// A full-key group is contained in the group identified by its 12+12
// prefix and length. Saturation at three can only admit extra candidates.
// Both consumers still regroup by their exact keys before making any edit.
struct ProducerCounts {
 static constexpr uint64_t capacity = uint64_t(1)<<25;
 static constexpr uint64_t format = 0x5353000000000000ULL | capacity;
 std::vector<uint8_t> slots,sample;
 uint64_t ordinal=0;
 std::string side;
 void open(const std::string& path){
  auto slash=path.find_last_of('/'); if(path.substr(slash+1)!="anchors.packed")return;
  side=path+".counts";sample.resize(65536);
  slots.resize(capacity/4);
 }
 static uint64_t hash(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;return x^(x>>31);}
 static unsigned screen(const AnchorRow&r) {
  const uint64_t prefix=((r.k1>>16)<<24)|(r.k2>>16);
  return unsigned(hash(prefix^hash(r.length))&(capacity-1));
 }
 void add(const AnchorRow&r){
  const auto k=screen(r); const unsigned sh=(k&3u)*2;
  auto&c=slots[k/4];if(((c>>sh)&3)<3)c+=1u<<sh;
  // Retain original full-key routing including the exact sample positions.
  if((++ordinal%1024)==0) {
   auto i=hash(r.k1^hash(r.k2)^hash(r.length))&65535;
   if(sample[i]<255)++sample[i];
  }
 }
 void close(){
  if(side.empty())return;
  // The unmodified prefix reader expects 26 bits of address space. Replicate
  // both halves on disk without allocating the 16 MiB image in memory.
  FILE*pf=fopen((side+".prefix").c_str(),"wbx");
  require(pf && fwrite(slots.data(),1,slots.size(),pf)==slots.size()
             && fwrite(slots.data(),1,slots.size(),pf)==slots.size() && fclose(pf)==0);
  FILE*f=fopen(side.c_str(),"wbx");
  require(f && fwrite(&format,sizeof format,1,f)==1
            && fwrite(sample.data(),1,sample.size(),f)==sample.size()
            && fwrite(slots.data(),1,slots.size(),f)==slots.size() && fclose(f)==0);
 }
};
