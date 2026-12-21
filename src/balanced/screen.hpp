// Exclude a row only when both of its half signatures occur exactly once.
// A donor, a duplicate or a rival necessarily has a repeated signature.
// Keep original chain lengths for choosing the >=64 lookup path.
struct Screen {
 struct Marks {uint16_t seen, repeated;};
 static_assert(sizeof(Marks)==4 && sizeof(Entry)==24);
 U rows,cap,kept=0;
 char *mem;
 unsigned char *omitted;
 U *ids,*heads;
 Marks *marks;
 Entry *entries=nullptr;
 bool reduced=false;
 static size_t pad(U w){return (size_t(2)*w+3)&~size_t(3);}
 Screen(char* p,U n,U w): rows(n),cap(w),mem(p),omitted(reinterpret_cast<unsigned char*>(p)),
     ids(reinterpret_cast<U*>(p+pad(w))),heads(reinterpret_cast<U*>(p+24ULL*n)),
     marks(reinterpret_cast<Marks*>(heads)) {
   check(w<=n && n>0 && pad(w)+4ULL*n<=16ULL*n,"screen extent");
   for(U b=0;b<2*cap;++b)new(marks+b) Marks{};
 }
 U bin(U h,int t)const{return t*cap+(mix(h)&(cap-1));}
 static uint16_t bit(U h){return uint16_t(1u<<(mix(h)>>28));}
 char* packed(U i)const{return mem+16ULL*rows+8ULL*i;}
 void note(U i,const U* h){
   memcpy(packed(i),h,8);
   for(int t=0;t<2;++t){
     auto& b=marks[bin(h[t],t)];auto mask=bit(h[t]);
     b.repeated|=b.seen&mask;b.seen|=mask;
   }
 }
 void select(){
   for(U i=0;i<rows;++i){
     U h[2];memcpy(h,packed(i),8);
     U a=bin(h[0],0),b=bin(h[1],1);
     if((marks[a].repeated&bit(h[0]))||(marks[b].repeated&bit(h[1])))ids[kept++]=i;
     else{
       if(omitted[a]<64)++omitted[a];
       if(omitted[b]<64)++omitted[b];
     }
   }
   // id[i] >= i. After reading that row, writing entry i may overwrite
   // the packed bytes through row i only. Fall back for dense buckets.
   reduced=pad(cap)+20ULL*kept<=16ULL*rows;
   if(!reduced)kept=rows;
   entries=reinterpret_cast<Entry*>(mem+(reduced?pad(cap)+4ULL*kept:0));
   for(U i=0;i<3*cap;++i)new(heads+i) U(0);
 }
 U original(U i)const{return reduced?ids[i]:i;}
 U missing(U b)const{return reduced?omitted[b]:0;}
 void release(){
   if(!reduced)return;
   const size_t page=size_t(sysconf(_SC_PAGESIZE));
   if(!page || page>1<<20)return;
   auto first=(reinterpret_cast<uintptr_t>(entries+kept)+page-1)/page*page;
   auto last=reinterpret_cast<uintptr_t>(heads)/page*page;
   if(first<last)madvise(reinterpret_cast<void*>(first),last-first,MADV_DONTNEED);
 }
};
