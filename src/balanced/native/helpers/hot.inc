// Once at most one dissenting vote remains, no second allele has two votes.
// Raw votes are independent of the finalized FASTQ. Integer tallies can be
// partitioned by member and combined exactly; no large-family cache is needed.
uint64_t correct_hot(const vector<Row>& rows,size_t lo,size_t hi,const File& x,const File& y,const File& out){
 const size_t n=hi-lo,length=rows[lo].len, lanes=min<size_t>(16,(n+511)/512);
 vector<vector<Counts>> partial(lanes,vector<Counts>(length));
 #pragma omp taskgroup
 for(size_t lane=0;lane<lanes;++lane){
  #pragma omp task firstprivate(lane) shared(partial,rows,x,y)
  {
   auto& cols=partial[lane];
   for(size_t t=lo+n*lane/lanes;t<lo+n*(lane+1)/lanes;++t){
    auto l=raw(x,rows[t].raw1),r=raw(y,rows[t].raw2);
    for(size_t p=0;p<length;++p){
     auto v=observe_raw(l,r,length,p);int c=v.choice;if(c<0)continue;
     auto& s=cols[p];++s.total;++s.count[c];if(v.a==c)s.left|=1u<<c;if(v.b==c)s.right|=1u<<c;
     s.best[c]=max({s.best[c],v.q,v.r});
    }
   }
  }
 }
 auto& cols=partial[0];string target(length,0);
 for(size_t p=0;p<length;++p){auto& s=cols[p];
  for(size_t i=1;i<lanes;++i){const auto& a=partial[i][p];s.total+=a.total;s.left|=a.left;s.right|=a.right;
   for(int c=0;c<4;++c){s.count[c]+=a.count[c];s.best[c]=max(s.best[c],a.best[c]);}}
  for(int c=0;c<4;++c)if(s.count[c]>=2&&s.total-s.count[c]<=1){target[p]="ACGT"[c];break;}
 }
 vector<uint64_t> changes(lanes);
 #pragma omp taskgroup
 for(size_t lane=0;lane<lanes;++lane){
  #pragma omp task firstprivate(lane) shared(changes,target,cols,rows,x,y,out)
  {
   uint64_t edits=0;
   for(size_t t=lo+n*lane/lanes;t<lo+n*(lane+1)/lanes;++t){
    const Row& row=rows[t];auto text=out.lines(row.out,3,length*2+5);
    const auto q=text.find('\n',length+1)+1;check(text[length]=='\n'&&text[length+1]=='+'&&q+length+1==text.size());
    Read left,right;bool loaded=false;
    for(size_t p=0;p<length;++p){char base=target[p];if(!base||base==text[p])continue;
     if(!loaded){left=raw(x,row.raw1);right=raw(y,row.raw2);loaded=true;}
     const auto v=observe_raw(left,right,length,p);const int c=allele(base),old=allele(text[p]);const auto& s=cols[p];
     if(old>=0&&v.a==old&&v.b==old)continue;
     if(s.count[c]<2u+(c==v.choice)||s.total-s.count[c]!=unsigned(v.choice>=0&&v.choice!=c))continue;
     bool single=(v.a==-2||v.b==-2)&&(v.a==old||v.b==old);
     if(single&&!(s.left&s.right&(1u<<c))&&s.best[c]<=max(v.q,v.r))continue;
     char cap=min(text[q+p],s.best[c]);check(pwrite(out.fd,&base,1,row.out+p)==1&&pwrite(out.fd,&cap,1,row.out+q+p)==1);++edits;
    }
   }changes[lane]=edits;
  }
 }
 uint64_t total=0;for(auto e:changes)total+=e;return total;
}
