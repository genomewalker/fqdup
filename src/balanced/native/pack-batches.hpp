// One owner per compressed mate. Input batches are drawn from the bounded
// channel. They become visible to merge workers only after all referenced
// bytes are readable, in original order. No circular wait on a worker.
void pack_batches(Channel& c,int fd,unsigned side) try {
 using Clock=std::chrono::steady_clock;
 uint64_t small=0,position=0,calls=0,compact=0,rows=0;
 double format=0,io=0;
 std::unique_ptr<char[]> bytes;size_t capacity=0;
 for(;;){
   Batch b=c.pop(c.loaded);
   if(!b.rows){c.push(c.ready,move(b));break;}
   auto started=Clock::now();
   if(capacity<b.end){
     capacity=b.end+(65535-b.end%65536);
     bytes.reset(new char[capacity]);
   }
   b.offset=position;b.packed.resize(b.rows);b.certified.resize(b.rows);
   size_t start=0,used=0;
   for(size_t j=0;j<b.rows;++j){
     auto line=&b.ends[4*j];
     size_t h=line[0]-start-1,n=line[1]-line[0]-1;
     size_t end=line[3];
     if(end>b.end||end<=start||used>start)fail("packing span");
     auto raw=View(b.data.data()+start,end-start);
     b.packed[j]=uint32_t(used);
     // A short representation proves uppercase A/C/G/T/N and Phred
     // in [0,50]. Preserve literal data whenever it cannot be proved.
     size_t z=backing::save(bytes.get()+used,raw,h,n,side);
     if(!z||z>raw.size())fail("packing bound");
     b.certified[j]=(z<raw.size() && line[2]-line[1]==2 && line[3]-line[2]==n+1);
     if(z<raw.size()&&static_cast<unsigned char>(bytes[used+1])<2)++small;compact+=b.certified[j];++rows;
     used+=z;start=end;
   }
   if(start!=b.end||used>uint64_t(INT64_MAX)-position)fail("packing extent");
   auto packed=Clock::now();
   for(size_t sent=0;sent<used;){
     ssize_t k=write(fd,bytes.get()+sent,used-sent);++calls;
     if(k<0&&errno==EINTR)continue;
     if(k<=0)fail("packed mate write");
     sent+=size_t(k);
   }
   position+=used;
   format+=std::chrono::duration<double>(packed-started).count();
   io+=std::chrono::duration<double>(Clock::now()-packed).count();
   c.push(c.ready,move(b));
 }
 fprintf(stderr,"stream_owner side=%u calls=%llu bytes=%llu rows=%llu compact=%llu small=%llu format=%.5f write=%.5f\n",side,(unsigned long long)calls,(unsigned long long)position,(unsigned long long)rows,(unsigned long long)compact,(unsigned long long)small,format,io);
} catch(const std::exception& e){fail(e.what());}
