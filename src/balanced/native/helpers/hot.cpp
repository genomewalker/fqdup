#include <omp.h>
#include "backing.hpp"
#include <string>
#include <string_view>
#include <array>
#include <vector>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fcntl.h>
#include <unistd.h>
#include "packed.hpp"
#include "range.hpp"
#include <future>
#include <fstream>
using namespace std;
void check(bool b){if(!b)throw runtime_error("invalid consensus input or I/O failure");}
struct File {
 int fd;
 File(const string& path,int mode):fd(open(path.c_str(),mode)){check(fd>=0);}
 ~File(){close(fd);}
 string lines(uint64_t offset,unsigned count,size_t hint)const {
  string s(max(size_t(512),hint),0);size_t got=0,start=0;
  while(true){
   ssize_t n=pread(fd,s.data()+got,s.size()-got,offset+got);check(n>0);got+=n;
   if(count==4 && s[0]==0){
    std::string_view wire(s.data(),got);
    if(!backing::complete(wire)){s.resize(backing::bytes(wire));continue;}
    backing::Record record;
    return std::string(record.materialize(wire));
   }
   while(start<got){auto p=(char*)memchr(s.data()+start,'\n',got-start);if(!p)break;
    start=p-s.data()+1;if(--count==0){s.resize(start);return s;}}
   if(got==s.size())s.resize(2*got);
  }
 }
};
int allele(char c){switch(c){case 'A':return 0;case 'C':return 1;case 'G':return 2;case 'T':return 3;default:return -1;}}
struct Read {string seq,qual;};
Read raw(const File& f,uint64_t off){
 auto s=f.lines(off,4,512);auto p=s.find('\n')+1,q=s.find('\n',p),r=s.find('\n',q+1)+1;
 check(s[0]=='@'&&s[q+1]=='+'&&q-p==s.size()-1-r);
 return {s.substr(p,q-p),s.substr(r,q-p)};
}
struct Row{uint64_t key,raw1,raw2,out;uint32_t len;};
struct Member{Read left,right,out;uint64_t qpos;};
Member fetch_left(const Row& r,const File& x,const File& out){
 auto s=out.lines(r.out,3,size_t(r.len)*2+5);auto q=s.find('\n',r.len+1)+1;
 check(s[r.len]=='\n'&&s[r.len+1]=='+'&&q+r.len+1==s.size());
 return {raw(x,r.raw1),{},{s.substr(0,r.len),s.substr(q,r.len)},r.out+q};
}
Member fetch(const Row& r,const File& x,const File& y,const File& out){auto m=fetch_left(r,x,out);m.right=raw(y,r.raw2);return m;}
struct Vote{int a,b,choice; char q,r;};
Vote observe_raw(const Read& left,const Read& right,size_t length,size_t p){
 size_t i=length-1-p;
 bool l=p<left.seq.size(),r=i<right.seq.size();
 int a=l?allele(left.seq[p]):-2,b=r?allele(right.seq[i]):-2;if(b>=0)b^=3;
 return {a,b,(a==-2?b:b==-2||a==b?a:-1),l?left.qual[p]:char(0),r?right.qual[i]:char(0)};
}
Vote observe(const Member& m,size_t p){return observe_raw(m.left,m.right,m.out.seq.size(),p);}
struct Counts{array<uint64_t,4> count{};unsigned left=0,right=0;uint64_t total=0;array<char,4> best{};};
#include "hot.inc"
uint64_t correct(const vector<Row>& rows,size_t lo,size_t hi,const File& x,const File& y,const File& out){
 if(hi-lo>512)return correct_hot(rows,lo,hi,x,y,out);
 vector<Counts> stats(rows[lo].len);
 vector<Member> cache;bool keep=hi-lo<=512;uint64_t edits=0;
 if(keep){
  cache.reserve(hi-lo);bool safe=true;
  for(size_t t=lo;t<hi;++t){cache.push_back(fetch_left(rows[t],x,out));const auto& m=cache.back();safe=safe && m.out.seq==cache.front().out.seq && m.left.seq.size()>=m.out.seq.size() && memcmp(m.left.seq.data(),m.out.seq.data(),m.out.seq.size())==0;}
  // Every nonabstaining vote equals the common output at that coordinate.
  if(safe)return 0;
 }
 for(size_t t=lo;t<hi;++t){
  auto m=keep?move(cache[t-lo]):fetch(rows[t],x,y,out);
  if(keep)m.right=raw(y,rows[t].raw2);
  for(size_t p=0;p<stats.size();++p){auto v=observe(m,p);int c=v.choice;if(c<0)continue;
   auto& s=stats[p];++s.total;++s.count[c];if(v.a==c)s.left|=1u<<c;if(v.b==c)s.right|=1u<<c;
   s.best[c]=max({s.best[c],v.q,v.r});}
  if(keep)cache[t-lo]=move(m);
 }
 for(size_t t=lo;t<hi;++t){auto m=keep?move(cache[t-lo]):fetch(rows[t],x,y,out);
  for(size_t p=0;p<stats.size();++p){auto& s=stats[p];if(s.total<2)continue;
   auto v=observe(m,p);int old=allele(m.out.seq[p]);if(old>=0&&v.a==old&&v.b==old)continue;
   for(int c=0;c<4;++c){if(c==old||s.count[c]<(2u+(c==v.choice))||s.total-s.count[c]!=unsigned(v.choice>=0&&v.choice!=c))continue;
    bool single=(v.a==-2||v.b==-2)&&(v.a==old||v.b==old);
    if(single&&!(s.left&s.right&(1u<<c))&&s.best[c]<=max(v.q,v.r))continue;
    char q=min(m.out.qual[p],s.best[c]);check(pwrite(out.fd,"ACGT"+c,1,rows[t].out+p)==1&&pwrite(out.fd,&q,1,m.qpos+p)==1);
    ++edits;break;
   }
  }
 }
 return edits;
}
int main(int argc,char** argv)try{
 check(argc==6); File notification(argv[4],O_RDONLY);char ready;check(read(notification.fd,&ready,1)==1 && ready=='A');string dir=argv[3];File x(argv[1],O_RDONLY),y(argv[2],O_RDONLY),out(dir+"/merged.fq",O_RDWR);
 // Hash collisions admit extra candidates. Full prefix and insert length determine membership.
 const unsigned mask=(1u<<26)-1;
 vector<uint8_t> slots((mask+1)/4);
 array<FILE*,128> shards{};array<size_t,128> sizes{};vector<Row> exceptions;
 auto process=[&](Row r,bool count){
  if(r.len<24)return;
  auto h=compact_anchor::ProducerCounts::hash(r.key^compact_anchor::ProducerCounts::hash(r.len));
  unsigned k=h&mask,shift=2*(k&3);auto& slot=slots[k/4];unsigned n=(slot>>shift)&3;
  if(count){if(n<3)slot+=1u<<shift;return;}if(n!=3)return;
  unsigned shard=h>>57;if(!shards[shard]){shards[shard]=tmpfile();check(shards[shard]);}
  check(fwrite(&r,sizeof r,1,shards[shard])==1);++sizes[shard];
 };
 auto scan=[&](){
  string path=dir+"/anchors.packed";ifstream input(path+".ranges",ios::binary);
  vector<compact_anchor::Mark> marks;compact_anchor::Mark mark{};
  while(input.read(reinterpret_cast<char*>(&mark),sizeof(mark)))marks.push_back(mark);
  check(input.eof()&&input.gcount()==0&&!marks.empty()&&marks.front().row==0&&marks.front().offset==8);
  auto collect=[&](size_t block){
   vector<Row> batch;
   compact_anchor::readrange(path,marks[block],marks[block+1],[&](AnchorRow a,uint64_t){
    if(a.length<24)return;
    Row r{((a.k1>>16)<<24)|(a.k2>>16),a.raw1,a.raw2,a.primary,a.length};
    unsigned k=compact_anchor::ProducerCounts::hash(r.key^compact_anchor::ProducerCounts::hash(r.len))&mask;
    if(((slots[k/4]>>(2*(k&3)))&3)==3)batch.push_back(r);
   });return batch;
  };
  constexpr size_t width=4;array<future<vector<Row>>,width> pool;
  size_t blocks=marks.size()-1;
  for(size_t i=0;i<min(width,blocks);++i)pool[i]=async(launch::async,collect,i);
  for(size_t i=0;i<blocks;++i){auto rows=pool[i%width].get();
   if(i+width<blocks)pool[i%width]=async(launch::async,collect,i+width);
   for(auto r:rows)process(r,false);
  }
 };

 // Ambiguous bases after position 12 can exclude a valid 12+12 key from the parent's 20+20 index.
 auto exceptional=[&](bool count){compact_anchor::read(dir+"/exception.packed",[&](AnchorRow a){
  if(a.length<24)return;
  uint64_t k=0;
  for(auto item:{pair<const File*,uint64_t>{&x,a.raw1},{&y,a.raw2}}){
   auto s=raw(*item.first,item.second).seq;if(s.size()<12)return;
   for(size_t j=0;j<12;++j){int b=allele(s[j]);if(b<0)return;k=k*4+b;}
  }
  process({k,a.raw1,a.raw2,a.primary,a.length},count);
 });};
 FILE* prefix=fopen((dir+"/anchors.packed.counts.prefix").c_str(),"rb");check(prefix && fread(slots.data(),1,slots.size(),prefix)==slots.size() && fgetc(prefix)==EOF && !ferror(prefix) && fclose(prefix)==0);exceptional(true);scan();exceptional(false);vector<uint8_t>().swap(slots);
 while(access(argv[5],F_OK)!=0){check(errno==ENOENT);usleep(1000);}
 unsigned long long edits=0,members=0;
 int workers=1;
 #pragma omp parallel for num_threads(8) schedule(dynamic) reduction(+:edits,members)
 for(unsigned i=0;i<128;++i){if(i==0)workers=omp_get_num_threads();if(!shards[i])continue;
  vector<Row> rows(sizes[i]);rewind(shards[i]);check(fread(rows.data(),sizeof(Row),rows.size(),shards[i])==rows.size());fclose(shards[i]);
  sort(rows.begin(),rows.end(),[](auto& a,auto& b){return a.key!=b.key?a.key<b.key:a.len<b.len;});
  for(size_t lo=0,hi;lo<rows.size();lo=hi){for(hi=lo+1;hi<rows.size()&&rows[lo].key==rows[hi].key&&rows[lo].len==rows[hi].len;++hi){}
   if(hi-lo<3)continue;
   members+=hi-lo;edits+=correct(rows,lo,hi,x,y,out);}
 }
 fprintf(stderr,"consensus_crew=%d largest=%zu\n",workers,*max_element(sizes.begin(),sizes.end()));
 fprintf(stderr,"consensus_members=%llu edited_bases=%llu\n",members,edits);
}catch(const exception& e){fprintf(stderr,"consensus: %s\n",e.what());return 1;}
