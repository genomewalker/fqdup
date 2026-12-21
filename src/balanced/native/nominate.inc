static void nominate_merged(EvidenceBlock& e,const Record& x,const Record& y,const string& dst,size_t off,size_t n){
 const size_t a=x.seq.size(),b=y.seq.size();
 if(a>255||b>255||n<max(a,b)||n>=a+b)return;
 if(!memcmp(x.seq.data()+n-b,dst.data()+off+n-b,a+b-n))return;
 for(size_t j=n-b;j<a;++j){
   size_t k=n-1-j;
   char c=x.seq[j];
   if(c==dst[off+j]||c=='N'||c!=raw_rc(y.seq[k]))continue;
   if(pair_veto(x,y,j)==n&&pair_veto(y,x,k)==n)
     e.pm.push_back({off,uint16_t(n),uint8_t(j),c,x.qual[j],y.qual[k],{}});
 }
}
static void nominate_pair (EvidenceBlock& e,const Record& x,const Record& y,const array<string,5>& d,size_t left,size_t){
 if(max(x.seq.size(),y.seq.size())>255)return;
 const auto& out=d[2];
 size_t p=out.find('\n',left)+1;
 const auto u=View(out).substr(p,out.find('\n',p)-p);
 // Paired restoration changes *both* mates. An R1 delta is necessary.
 if(u!=x.seq.substr(0,u.size()))e.early.push_back(left);
}
