static bool wants_vote(const string& a,size_t ao,const string& b,size_t bo){
 auto field=[](const string& s,size_t o){auto h=s.find('\n',o)+1,n=s.find('\n',h)-h;return pair<View,View>{View(s).substr(h,n),View(s).substr(h+n+3,n)};};
 auto [x,q]=field(a,ao);auto [y,u]=field(b,bo);if(min(x.size(),y.size())<20)return false;
 static thread_local string reverse,qualities;
 reverse.resize(y.size());qualities.resize(y.size());
 for(size_t i=0;i<y.size();++i){char c=y[y.size()-1-i];switch(c){case 'A':c='T';break;case 'C':c='G';break;case 'G':c='C';break;case 'T':c='A';break;}reverse[i]=c;qualities[i]=u[y.size()-1-i];}
 bool found=false,has=false;
 for(size_t n=min(x.size(),y.size());n>=10;--n){size_t off=x.size()-n;
 unsigned limit=max(size_t(2),n/10),mm=0;size_t i=0;
 for(;i+32<=n;i+=32){auto p=_mm256_loadu_si256((const __m256i*)(x.data()+off+i));auto r=_mm256_loadu_si256((const __m256i*)(reverse.data()+i));unsigned matches=_mm256_movemask_epi8(_mm256_cmpeq_epi8(p,r));mm+=__builtin_popcount(~matches);if(mm>limit)break;}
 if(mm>limit)continue;
 for(;i<n&&mm<=limit;++i)mm+=x[off+i]!=reverse[i];if(mm>limit)continue;
 if(found)return false;found=true;
 if(mm)for(size_t j=0;j<n;++j)if(x[off+j]!=reverse[j]&&min(q[off+j],qualities[j])>=53){has=true;break;}
 }return has;
}
