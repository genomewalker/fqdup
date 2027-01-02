// Build as a stand-alone test with the same C++20 and AVX2 flags as guard.
#define main guard_entry_for_test
#include "../src/balanced/guard.cpp"
#undef main

static void put(const string& path,string_view s){
 ofstream out(path,ios::binary);
 out.write(s.data(),s.size());
 out.close();
 check(bool(out),"fixture write");
}

static void trial(const string& old,const vector<pair<L,string>>& edits,bool dense=false){
 string expected,added,raw;
 size_t cursor=0;
 for(const auto& [pos,lit]:edits){
  Insertion ins{pos,added.size(),lit.size()};
  raw.append(reinterpret_cast<const char*>(&ins),sizeof(ins));
  expected+=old.substr(cursor,pos-cursor);expected+=lit;
  added+=lit;cursor=pos;
 }
 expected+=old.substr(cursor);
 put("orig",old);put("extra",added);put("plan",raw);
 File f("orig",O_RDWR),e("extra");
 Layout layout("plan",f.fd,e.fd);
 if(dense){
   build_index(f,e,layout,{},0,"alternate");
   check(filesystem::exists("alternate"),"expected alternate destination");
 }else{
   // Force a stripe crossing even for short input, plus a partial last block.
   vector<Stripe> stripes(3);
   pool(3,[&](U i){
    IndexWriter w(layout,f,e,f.fd,stripes[i],old.size()*i/3,old.size()*(i+1)/3);
    w.finish(i==2);
   });
   for(auto& s:stripes)s.flush(f.fd,UINT64_MAX);
 }
 string got(expected.size(),0);
 check(Layout::extent(f.fd)==expected.size()&&f.read(got.data(),got.size(),0)==got.size()&&got==expected,"differential bytes");
 for(size_t p=0;p<old.size();p+=199){
  L dest=p;
  for(const auto& [pos,lit]:edits)if(pos<=p)dest+=lit.size();
  check(layout.translated(p)==dest&&got.at(dest)==old[p],"late edit translation");
 }
}

// Index straddling and aligned records while an early insertion keeps
// the previous blocks alive. Read back the addresses and both hashes
// across multiple full length pages and the final short page.
static void test_index_carry(){
 constexpr size_t step=Stripe::step, n=255;
 string original(9*step+777,'x'), insert(step+19,'y');
 vector<L> starts;
 for(size_t block=0;block<9;block++){
  for(size_t i=0;i<100;i++)starts.push_back(block*step+256+301*i);
  if(block<8)starts.push_back((block+1)*step-(block%2?1:n));
 }
 for(L start:starts){
  for(size_t i=0;i<n;++i)original[start+i]="ACGT"[(i+start)%4];
  original[start+n]='\n';
 }
 Insertion cut{9,0,insert.size()};
 put("orig",original);put("extra",insert);
 put("plan",string_view(reinterpret_cast<char*>(&cut),sizeof cut));
 File src("orig",O_RDWR),extra("extra"),log("slots",O_CREAT|O_TRUNC|O_RDWR);
 Layout plan("plan",src.fd,extra.fd);
 use_length[n]=true;bucket[n].fd=log.fd;
 Stripe stripe;Spill spill;
 IndexWriter writer(plan,src,extra,src.fd,stripe,0,original.size());
 for(L start:starts)writer.index({0,0,start,start+1,start,n,0},spill);
 writer.finish(true);stripe.flush(src.fd,UINT64_MAX);spill.finish();
 check(Layout::extent(log.fd)==starts.size()*sizeof(Slot),"slot extent");
 vector<Slot> slots(starts.size());
 auto bytes=slots.size()*sizeof(Slot);
 check(log.read(slots.data(),bytes,0)==bytes,"slot read");
 for(size_t i=0;i<starts.size();i++){
  const auto& row=slots[i];
  const char* p=original.data()+starts[i];
  check(row.pos==starts[i]+insert.size()&&row.x==starts[i]&&row.y==starts[i]+1,"slot address");
  check(row.h[0]==digest(p,n/2)&&row.h[1]==digest(p+n/2,n-n/2),"slot hashes");
 }
 string got(original.size()+insert.size(),0);
 check(src.read(got.data(),got.size(),0)==got.size()&&got==original.insert(cut.before,insert),"buffer lifetime");
 bucket[n].fd=-1;use_length[n]=false;
}

int main(){
 Obs evidence[129];
 fill_n(evidence,129,Obs{0,1});
 evidence[0]={1,0};
 if(supports_edit(evidence,2)||!supports_edit(evidence,3))return 40;
 evidence[1]={1,0};
 if(supports_edit(evidence,129))return 41;
 fill_n(evidence,129,Obs{1,1});
 if(supports_edit(evidence,129))return 42;
 evidence[0]={0,1};
 if(!supports_edit(evidence,2))return 43;
 test_index_carry();
 constexpr L block=Stripe::step;
 string s(6*block+9,0);
 for(size_t i=0;i<s.size();i++)s[i]=char(i%251);
 trial(s,{});
 trial("",{{0,"first"},{0,"last"}});
 trial(s,{{0,"start"},{block,"a"},{block,"b"},{s.size()/3-1,string(block+9,'r')},
          {s.size()/3,"boundary"},{2*s.size()/3,"second"},{s.size(),"end"}});
 trial(s,{{1,string(16*1024*1024+1,'z')}},true);
 put("extra","x");
 File f("orig"),e("extra");
 for(Insertion bad:vector<Insertion>{{1,0,0},{1,1,1},{s.size()+1,0,1},{0,0,2}}){
  put("plan",string_view(reinterpret_cast<char*>(&bad),sizeof bad));
  bool failed=false;
  try {Layout layout("plan",f.fd,e.fd);}catch(const runtime_error&){failed=true;}
  check(failed,"bad journal accepted");
 }
 cout<<"index carry, 4 layouts and 4 malformed-journal checks passed\n";
}
