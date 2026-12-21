#include <cstdint>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
struct Window{
 backing::Record saved;
 int fd;uint64_t total,start=0;size_t size=0;char* mem=nullptr;
 explicit Window(string path):fd(open(path.c_str(),O_RDONLY)){struct stat st{};check(fd>=0&&!fstat(fd,&st),"input");total=st.st_size;}
 ~Window(){if(mem)munmap(mem,size);close(fd);}
 string_view record(uint64_t off){
 check(off<total,"record offset");
 constexpr size_t block=1<<20;
 if(!mem||off<start||off>=start+size||min<uint64_t>(8192,total-off)>start+size-off){
 if(mem)munmap(mem,size);start=off&~uint64_t(block-1);size=min<uint64_t>(block+8192,total-start);
 mem=(char*)mmap(nullptr,size,PROT_READ,MAP_PRIVATE,fd,start);check(mem!=MAP_FAILED,"map raw");}
 return saved.materialize({mem+(off-start),size-(off-start)});
 }
};
struct RawView{string_view seq,qual,id;};
RawView decode(string_view bytes){array<string_view,4> lines;
 for(auto& line:lines){auto n=bytes.find('\n');if(n==bytes.npos)return {};line=bytes.substr(0,n);bytes.remove_prefix(n+1);}
 check(!lines[0].empty()&&lines[0][0]=='@'&&lines[2]=="+"&&lines[1].size()==lines[3].size(),"raw FASTQ");
 auto name=lines[0].substr(1);name=name.substr(0,name.find_first_of(" \t"));if(name.ends_with("/1")||name.ends_with("/2"))name.remove_suffix(2);
 return {lines[1],lines[3],name};
}
