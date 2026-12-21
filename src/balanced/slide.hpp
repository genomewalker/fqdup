// Fast path for a private, already materialized tmpfs file. The native
// producer and all writers of corrections have been joined by this point.
#include <sys/vfs.h>
#include <linux/magic.h>
struct Slide {
 const Layout &plan; const File &extra;
 char *data;
 L lo,hi,cur,drain,retire,page;
 size_t edit;
 vector<char> &outbox;
 Spill spill;
 static constexpr L step=512*1024;
 Slide(const Layout& l,const File& e,char* d,L begin,L end,bool last,
       vector<char>& pending,L ps):
   plan(l),extra(e),data(d),lo(begin),hi(last?end+l.added:end),cur(end),
   drain(max(hi,begin+l.shift(l.lower(begin)))),retire(hi/ps*ps),page(ps),
   edit(last?l.cuts.size():l.lower(end)),outbox(pending) {
   check(begin<=end && end+l.shift(edit)>=drain,"invalid stripe");
   outbox.resize(end+l.shift(edit)-drain);
 }
 // Descending moves cannot clobber any unread source to their left.
 // Save the part that would touch another worker BEFORE the overlapping
 // memmove. All workers finish before any outbox is written back.
 void place(L dest,L len,L src,bool insertion){
   if(!len || (!insertion && dest==src)) return;
   check(dest>=lo && (insertion || dest>=src),"left shift");
   const L here=dest<hi?min(len,hi-dest):0;
   auto transfer=[&](char *to,L from,L n){
     if(insertion)check(extra.read(to,n,from)==n,"short insertion");
     else memmove(to,data+from,n);
   };
   if(here<len){
     check(dest+here>=drain && dest+len<=drain+outbox.size(),"spill extent");
     transfer(outbox.data()+(dest+here-drain),src+here,len-here);
   }
   if(here)transfer(data+dest,src,here);
 }
 void move_to(L stop){
   check(lo<=stop&&stop<=cur,"backward frontier");
   // A cut at a boundary belongs to its right stripe. At EOF the last
   // stripe owns any append, including multiple inserts at the same byte.
   while(edit&&plan.cuts[edit-1].before>=stop){
     auto c=plan.cuts[edit-1];
     check(c.before<=cur,"cut order");
     place(c.before+plan.shift(edit),cur-c.before,c.before,false);
     place(c.before+c.begin,c.size,c.begin,true);
     --edit;cur=c.before;
   }
   place(stop+plan.shift(edit),cur-stop,stop,false);
   cur=stop;
   // Discard PTEs for finished shared pages, never discard file contents.
   const L edge=(cur+plan.shift(edit)+page-1)/page*page;
   if(retire>edge && retire-edge>=step){
     check(!madvise(data+edge,retire-edge,MADV_DONTNEED),"retire merged pages");
     retire=edge;
   }
 }
 void bound(L start){
   while(cur-start>step)move_to(cur-step);
 }
 // Keep just one 65,536-row range (plus its final partial block). Decode
 // the original deltas forward, then consume spans from the highest first.
 // Store differences from the range mark, never truncate a large offset.
 template<class Word> struct Span {Word pos,x,y;};
 vector<Span<U>> small;
 vector<Span<L>> wide;
 vector<uint8_t> lengths;
 void range(const Slice& sl){
   check(sl.b.row>=sl.a.row&&sl.b.row-sl.a.row<=65536+compact_anchor::Writer::block_limit,"oversized range");
   if(max({sl.b.primary-sl.a.primary,sl.b.raw1-sl.a.raw1,sl.b.raw2-sl.a.raw2})<=UINT32_MAX)
      fold(sl,small);
   else fold(sl,wide);
 }
 template<class Word>
 void fold(const Slice& sl,vector<Span<Word>>& rows){
   rows.clear();lengths.clear();
   if(!rows.capacity())rows.reserve(65536+compact_anchor::Writer::block_limit);
   if(!lengths.capacity())lengths.reserve(65536+compact_anchor::Writer::block_limit);
   compact_anchor::readrange(sl.file,sl.a,sl.b,[&](const AnchorRow& r,L){
     if(r.length>=2&&r.length<=255&&use_length[r.length]){
       rows.push_back({Word(r.primary-sl.a.primary),Word(r.raw1-sl.a.raw1),Word(r.raw2-sl.a.raw2)});
       lengths.push_back(uint8_t(r.length));
     }
   });
   for(size_t j=rows.size();j--;){
     auto& a=rows[j];
     struct {L pos,x,y;U n;} r{a.pos+sl.a.primary,a.x+sl.a.raw1,a.y+sl.a.raw2,lengths[j]};
     check(r.pos>=lo&&r.pos<cur&&r.n<cur-r.pos,"reversed anchor extent");
     bound(r.pos+r.n+1);
     check(data[r.pos+r.n]=='\n',"merged span terminator");
     // Scan the pending cuts only between this position and the frontier.
     while(hash_edit && plan.cuts[hash_edit-1].before>r.pos)--hash_edit;
     spill.add(r.n,data+r.pos,r.pos+plan.shift(hash_edit),r.x,r.y);
   }
 }
 size_t hash_edit=0;
 void finish(){
   bound(lo);move_to(lo);spill.finish();
   check(edit==plan.lower(lo),"unfinished stripe");
 }
};

static bool slide_index(File& merged,const File& extra,const Layout& plan,
                        const vector<Slice>& slices,size_t canonical,const vector<L>& bounds){
 const auto page=sysconf(_SC_PAGESIZE);
 struct statfs fs{};
 if(page<=0 || fstatfs(merged.fd,&fs) || fs.f_type!=TMPFS_MAGIC)return false;
 // Each interior boundary can spill at most the cumulative shift at
 // that point. The final stripe writes the extension directly.
 vector<L> chosen;
 const L budget=16*1024*1024;
 for(size_t n=min<size_t>(10,canonical);n>bounds.size()-1;--n){
   vector<L> b(n+1);b[n]=plan.original;
   L reserved=0;
   for(size_t i=1;i<n;i++){
     L pos=slices[canonical*i/n].a.primary;
     check(pos<plan.original,"bad stripe mark");
     char seq[256];auto got=merged.read(seq,sizeof seq,pos);
     check(got,"missing stripe mark");
     const auto end=static_cast<const char*>(memchr(seq,'\n',got));
     b[i]=end?pos+L(end-seq)+1:pos;
     check(b[i]>=b[i-1]&&b[i]<=plan.original,"unordered stripe");
     reserved+=plan.shift(plan.lower(b[i]));
     if(reserved>budget)break;
   }
   if(reserved<=budget){chosen=move(b);break;}
 }
 const auto& edges=chosen.empty()?bounds:chosen;
 const L extent=plan.original+plan.added;
 if(extent>L(PTRDIFF_MAX))return false;
 // Preallocate only the extension. Never fall back after starting edits.
 auto p=mmap(nullptr,extent,PROT_READ|PROT_WRITE,MAP_SHARED,merged.fd,0);
 if(p==MAP_FAILED)return false;
 struct Unmap{void* ptr;L n;~Unmap(){munmap(ptr,n);}} mapped{p,extent};
 check(!posix_fallocate(merged.fd,plan.original,plan.added),"extend merged file");
 char *data=static_cast<char*>(p);
 size_t workers=edges.size()-1;
 vector<vector<char>> pending(workers);
 vector<L> offsets(workers);
 pool(workers,[&](U i){
    Slide w(plan,extra,data,edges[i],edges[i+1],i+1==workers,pending[i],page);
    offsets[i]=w.drain;
    w.hash_edit=w.edit;
    for(size_t j=canonical*(i+1)/workers;j>canonical*i/workers;)
      w.range(slices[--j]);
    w.finish();
 });
 L bytes=0;
 for(auto& p:pending)bytes+=p.size();
 check(bytes<=budget,"spill budget exceeded");
 cerr<<"slide_threads="<<workers<<" spill_bytes="<<bytes<<"\n";
 for(size_t i=0;i<workers;++i)if(!pending[i].empty())
   memcpy(data+offsets[i],pending[i].data(),pending[i].size());
 return true;
}
