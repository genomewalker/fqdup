#include "header.inc"
#include <cstdint>
int main(int argc,char**argv){
 if(argc!=4)return 2;fstream out(argv[1],ios::in|ios::out|ios::binary);Reader a(argv[2]),b(argv[3]);check(out.good(),"merged");
 uint64_t off,left,right;string id,old,alt;set<uint64_t> seen;size_t edits=0;
 while(cin>>off>>left>>right>>id>>old>>alt){
 check(old!=alt&&old.size()==alt.size()&&seen.insert(off).second,"proposal");a.f.seekg(left);b.f.seekg(right);a.next();b.next();auto clean=[](string s){if(s.ends_with("/1")||s.ends_with("/2"))s.resize(s.size()-2);return s;};check(a.r.id==clean(id)&&b.r.id==a.r.id,"raw ids");
 out.seekg(off);string seq,plus,qual;check(getline(out,seq)&&getline(out,plus)&&getline(out,qual)&&seq==old&&plus=="+"&&qual.size()==old.size(),"merged offsets");
 for(size_t j=0;j<old.size();++j){if(old[j]==alt[j])continue;size_t k=old.size()-j-1;int q=20;bool supported=false;
 if(j<a.r.s.size()&&a.r.s[j]==alt[j]){q=min(q,a.r.q[j]-33);supported=true;}
 if(k<b.r.s.size()&&rc(b.r.s[k])==alt[j]){q=min(q,b.r.q[k]-33);supported=true;}
 check(supported&&q>=0,"raw support");out.seekp(off+j);out.put(alt[j]);out.seekp(off+old.size()+3+j);out.put(char(q+33));check(out.good(),"write");++edits;
 }}
 check(cin.eof(),"input");out.close();check(out.good(),"close");cerr<<seen.size()<<" "<<edits<<"\n";
}
