  auto witnessed_long_merge=[&](){
   if(!keyrow.two_possible||count<2||a.length()!=x.seq.size()||b.length()!=y.seq.size())return false;
   vector<SavedDonor> left,right;
   if(!load_family(left,count,refs.data(),1,donor_fd[0],x.id)||
      !load_family(right,count,refs.data(),2,donor_fd[1],x.id))return false;
   size_t n=0;
   vector<size_t> witnesses;
   auto same_end=[](const Record& src,const Record& other){
    if(src.seq.size()<32||other.seq.size()!=src.seq.size())return false;
    unsigned mismatches=0;
    for(size_t p=0;p<32;++p)if(src.seq[p]!=other.seq[p]){
     if(++mismatches>2||std::min(src.qual[p],other.qual[p])>=53)return false;
    }
    return true;
   };
   for(size_t h=0;h<count;++h){
    const auto& u=left[h].rec;const auto& v=right[h].rec;
    if(u.id!=v.id)fail("family mismatch");
    if(!same_end(x,u)||!same_end(y,v))continue;
    ar::fastq da(u.header,string(u.seq),string(u.qual)),db(v.header,string(v.seq),string(v.qual));
    db.reverse_complement();auto al=aligner.align_paired_end(da,db,2);
    if(al.type()!=ar::alignment_type::mergeable)continue;
    auto length=al.insert_size(da,db);
    if(length<=std::max(da.length(),db.length())||length>da.length()+db.length())return false;
    size_t off=length-db.length(),overlap=da.length()-off;
    if(overlap<11||View(da.sequence()).substr(off)!=View(db.sequence()).substr(0,overlap))continue;
    unsigned mask=0,good=0;
    for(size_t j=0;j<overlap;++j){
     auto z=View("ACGT").find(da.sequence()[off+j]);if(z==View::npos)continue;
     if(da.qualities()[off+j]>=53&&db.qualities()[j]>=53){++good;mask|=1u<<z;}
    }
    if(good<8||__builtin_popcount(mask)<3)continue;
    if(n&&n!=length)return false;
    if(!second_geometry_agrees(u.id,u.seq,u.qual,v.seq,v.qual,a2,length))continue;
    n=length;witnesses.push_back(h);
   }
   if(witnesses.size()<2)return false;
   View s1=View(data[2]).substr(starts[1],a.length()),s2=View(data[3]).substr(starts[2],b.length());
   string seq,quality;seq.reserve(n);quality.reserve(n);
   unsigned supported=0;
   for(size_t p=0;p<n;++p){
    size_t j=n-1-p;bool has1=p<s1.size(),has2=j<s2.size();
    char u=has1?s1[p]:'N',v=has2?flip(s2[j]):'N';
    int q1=has1?x.qual[p]-33:0,q2=has2?y.qual[j]-33:0;
    if(!has2||!has1){seq+=has1?u:v;quality+=char(33+(has1?q1:q2));continue;}
    char endorsed=0;size_t votes=0;
    for(auto h:witnesses){
     auto& l=left[h].rec;auto& r=right[h].rec;
     if(l.qual[p]<63||r.qual[j]<63)continue;
     char allele=l.seq[p];if(allele!=flip(r.seq[j])||View("ACGT").find(allele)==View::npos)continue;
     if(endorsed&&allele!=endorsed)return false;
     endorsed=allele;++votes;
    }
    if(u==v && u!='N'){
     if(endorsed&&endorsed!=u)return false;
     if(votes>=2&&std::min(q1,q2)>=20)++supported;
     seq+=u;quality+=char(33+(u==x.seq[p]&&s2[j]==y.seq[j]?std::min(60,q1+q2):std::max(q1,q2)));continue;
    }
    if(votes<2||(endorsed!=u&&endorsed!=v))return false;
    seq+=endorsed;quality+=char(33+std::max(0,endorsed==u?q1-q2:q2-q1));
   }
   if(supported<6||seq.find_first_not_of("ACGT")!=string::npos)return false;
   data[2].resize(previous[1]);data[3].resize(previous[2]);
   auto& out=data[0];auto length=to_string(n);
   out+=x.header;out+=" FQT=v1;ch=merged;m=0;olen=";out+=length;out+=";s=0;e=";out+=length;out+='\n';out+=seq;out+="\n+\n";out+=quality;out+='\n';
   return true;
  };
