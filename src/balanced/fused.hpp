// Finalize the insertion journal while hashing the original merged bases.
// Spans and protection records use pre-insertion offsets. Inserted molecules
// retain extraBit provenance and never become correction targets.
struct Insertion { L before,begin,size; };
static_assert(sizeof(Insertion)==24);
struct Layout {
 vector<Insertion> cuts;
 L original=0, added=0;
 static L extent(int fd){
  struct stat st{};
  check(!fstat(fd,&st)&&st.st_size>=0,"merged file extent");
  return st.st_size;
 }
 Layout(const string& path,int fd,int extra){
  original=extent(fd);added=extent(extra);
  check(added<=L(INT64_MAX)-original,"merged output overflow");
  File journal(path);
  const L bytes=extent(journal.fd);
  check(bytes%sizeof(Insertion)==0,"truncated insertion journal");
  cuts.resize(bytes/sizeof(Insertion));
  if(bytes)check(journal.read(cuts.data(),bytes,0)==bytes,"short insertion journal");
  L prev=0,used=0;
  for(auto c:cuts){
   check(c.before>=prev&&c.before<=original&&c.begin==used&&c.size&&c.size<=added-used,"invalid insertion");
   prev=c.before;used+=c.size;
  }
  check(used==added,"unindexed insertion");
 }
 size_t lower(L pos)const{
  return lower_bound(cuts.begin(),cuts.end(),pos,[](const Insertion& a,L b){return a.before<b;})-cuts.begin();
 }
 L shift(size_t i)const{return i<cuts.size()?cuts[i].begin:added;}
 L translated(L pos)const{
  check(pos<original,"original merged coordinate");
  return pos+shift(lower(pos+1));
 }
};

using Chunk=shared_ptr<char[]>;
struct OutputBlock{L offset;Chunk bytes;size_t first,count;bool recyclable=true;};
struct Stripe {
 static constexpr size_t step=256*1024;
 deque<OutputBlock> pending;
 vector<Chunk> free;
 Chunk acquire(){
  if(free.empty())return Chunk(new char[step+256]);
  auto b=move(free.back());free.pop_back();return b;
 }
 void flush(int fd,L limit){
  // The pending ranges share the original input blocks. Keep a block
  // alive until its last range has been written and hashed.
  while(!pending.empty()){
   auto& b=pending.front();
   if(b.offset+b.count>limit)break;
   size_t n=0;
   while(n<b.count){
    auto z=pwrite(fd,b.bytes.get()+b.first+n,b.count-n,b.offset+n);
    if(z<0&&errno==EINTR)continue;
    check(z>0,"merged write");n+=z;
   }
   if(b.recyclable && b.bytes.use_count()==1)free.push_back(move(b.bytes));
   pending.pop_front();
  }
 }
};

// Each worker owns a contiguous range in source and destination. In-place
// writes can only move right. Hold bytes past the read frontier until safe.
// A final join protects the unread prefix of the next worker's stripe.
struct IndexWriter {
 const Layout& plan;const File& src;const File& extra;int dest;
 Stripe& stripe;
 L cur,end;size_t edit;
 Chunk buffer;size_t valid=0;L base=0;
 IndexWriter(const Layout& l,const File& f,const File& x,int out,Stripe& s,L start,L stop)
  :plan(l),src(f),extra(x),dest(out),stripe(s),cur(start),end(stop),edit(l.lower(start)),base(start){}
 void chunk(){
  const size_t keep=min<size_t>(256,valid),n=min<L>(Stripe::step,end-cur);
  check(n>0,"merged index past end");
  // Carry at most one anchor straddling this block. Only recycle storage
  // when no delayed output still refers to its old contents.
  if(buffer.use_count()==1){
   memmove(buffer.get(),buffer.get()+valid-keep,keep);
  }else{
   auto fresh=stripe.acquire();
   if(keep)memcpy(fresh.get(),buffer.get()+valid-keep,keep);
   buffer=move(fresh);
  }
  valid=keep+n;base=cur-keep;
  char* data=buffer.get()+keep;
  check(src.read(data,n,cur)==n,"short merged input");
  L stop=cur+n;
  const L shift=plan.shift(edit);
  if(dest!=src.fd||shift|| (edit<plan.cuts.size()&&plan.cuts[edit].before<stop)){
   L p=cur;
   while(edit<plan.cuts.size()&&plan.cuts[edit].before<stop){
    auto c=plan.cuts[edit++];
    if(c.before>p)stripe.pending.push_back({p+c.begin,buffer,size_t(p-base),size_t(c.before-p)});
    insert(c);p=c.before;
   }
   if(stop>p)stripe.pending.push_back({p+plan.shift(edit),buffer,size_t(p-base),size_t(stop-p)});
  }
  cur=stop;stripe.flush(dest,dest==src.fd?cur:UINT64_MAX);
 }
 void insert(Insertion c){
  while(c.size){
   size_t n=min<L>(Stripe::step,c.size);
   // Insertions can be tiny and numerous. Never retain a full chunk
   // just to hold one short record.
   Chunk bytes(new char[n]);
   check(extra.read(bytes.get(),n,c.begin)==n,"short inserted record");
   stripe.pending.push_back({c.before+c.begin,move(bytes),0,n,false});
   if(dest!=src.fd)stripe.flush(dest,UINT64_MAX);
   c.begin+=n;c.size-=n;
  }
 }
 void index(const AnchorRow& r,Spill& spill){
  if(r.length<2||r.length>255||!use_length[r.length])return;
  check(r.primary<end&&r.length<end-r.primary,"invalid merged span");
  while(cur<=r.primary+r.length)chunk();
  check(r.primary>=base,"unsorted anchors");
  auto p=buffer.get()+(r.primary-base);
  check(p[r.length]=='\n',"merged span terminator");
  while(hash_edit<plan.cuts.size()&&plan.cuts[hash_edit].before<=r.primary)++hash_edit;
  spill.add(r.length,p,r.primary+plan.shift(hash_edit),r.raw1,r.raw2);
 }
 size_t hash_edit=0;
 void finish(bool last){
  while(cur<end)chunk();
  if(last)while(edit<plan.cuts.size())insert(plan.cuts[edit++]);
 }
};

#include "slide.hpp"
void build_index(File& merged,const File& extra,const Layout& plan,const vector<Slice>& slices,
                 size_t canonical,const string& alternate){
 // Keep the delayed-output window bounded even for dense insertions.
 constexpr L budget=16*1024*1024;
 unique_ptr<File> tmp;
 if(plan.added>budget)tmp=make_unique<File>(alternate,O_CREAT|O_EXCL|O_RDWR);
 const int dest=tmp?tmp->fd:merged.fd;
 size_t workers=min<size_t>(10,max<size_t>(1,canonical));
 if(!tmp&&plan.added)workers=min<L>(workers,budget/plan.added);
 vector<Stripe> stripes(workers);
 vector<L> bounds(workers+1);
 bounds.back()=plan.original;
 for(size_t i=1;i<workers;i++){
  // Range marks refer to the preceding anchor's sequence start. Include
  // its entire indexable span in the preceding worker's readable range.
  L p=slices[canonical*i/workers].a.primary;
  char seq[256];auto n=merged.read(seq,sizeof seq,p);
  check(n&&p<plan.original,"invalid range mark");
  const auto q=static_cast<const char*>(memchr(seq,'\n',n));
  bounds[i]=q?p+L(q-seq)+1:p;
  check(bounds[i]>=bounds[i-1]&&bounds[i]<=plan.original,"merged stripe order");
 }
 bool mapped=false;
 if(!tmp&&plan.added&&plan.original)
   mapped=slide_index(merged,extra,plan,slices,canonical,bounds);
 if(!mapped){
 pool(workers,[&](U i){
  IndexWriter w(plan,merged,extra,dest,stripes[i],bounds[i],bounds[i+1]);
  w.hash_edit=plan.lower(bounds[i]);
  Spill spill;
  for(size_t j=canonical*i/workers;j<canonical*(i+1)/workers;j++){
   const auto& sl=slices[j];
   compact_anchor::readrange(sl.file,sl.a,sl.b,[&](const AnchorRow& r,L){w.index(r,spill);});
  }
  w.finish(i+1==workers);spill.finish();
 });
 for(auto& s:stripes)s.flush(dest,UINT64_MAX);
 }
 check(Layout::extent(dest)==plan.original+plan.added,"merged output size");
 if(tmp)swap(merged.fd,tmp->fd);
 // Exceptional anchors are sparse. Read them at their final addresses.
 if(canonical<slices.size()){
  atomic<size_t> next{canonical};
  pool(min<size_t>(10,slices.size()-canonical),[&](U){
   Spill spill;Window window{merged};
   for(;;){
    auto j=next++;if(j>=slices.size())break;
    const auto& sl=slices[j];
    compact_anchor::readrange(sl.file,sl.a,sl.b,[&](const AnchorRow& r,L){
     if(r.length<2||r.length>255||!use_length[r.length])return;
     auto pos=plan.translated(r.primary);auto s=window.at(pos,r.length+1);
     check(s[r.length]=='\n',"exception offset");
     spill.add(r.length,s,pos,r.raw1,r.raw2);
    });
   }
   spill.finish();
  });
 }
 if(mapped)cerr<<"mapped_slide active\n";
 cerr<<"merged_index source="<<plan.original<<" insertions="<<plan.cuts.size()
     <<" added="<<plan.added<<" stripes="<<workers<<" alternate="<<bool(tmp)<<"\n";
}
