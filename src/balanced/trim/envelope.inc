struct Block {
    int row,end,len;
    double sum;
    double rate()const{return sum/len;}
};
struct Segment {double sum, price;int len;};
struct Workspace {
    vector<unsigned char> obs,weak;
    vector<Match> links;
    vector<double> errors;
    vector<Segment> hull;
};
// Cache the window's weak-call count. Look up the very same fitted cells
// as Model::prob. Keep the sum and adjacent-block merge order unchanged.
void frontier(vector<Block>& v,int row,const Mate& m,const Model& model,Workspace& ws,double& budget){
    int n=int(m.s.size());
    const char* s=m.s.data();
    const char* q=m.q.data();
    ws.weak.resize(size_t(n)+9);
    auto weak=ws.weak.data()+4;
    for(int i=0;i<n;++i){check(unsigned(q[i]-33)<94);weak[i]=(s[i]=='N'||q[i]<53);}
    fill_n(weak+n,5,0);
    static constexpr int context[]={0,1,2,2,3,3,3,3,3};
    int count=0;
    int first=m.l+1;
    for(int k=first-4;k<=first+4;++k)count+=weak[k];
    ws.errors.resize(n);
    auto rates=model.table[6].data();
    const int mate=row%2;
    int stop=n;
    for(int i=first;i<n;++i){
        if(i>=m.r&&s[i]=='N'){stop=i;break;}
        const int base=(s[i]>>1)&3;
        const int edge=min(i,n-1-i);
        const int dist=(edge>=5)+(edge>=20);
        const int side=(q[i]-33)*2+(i>=m.r);
        const int ctx=context[count-weak[i]];
        const int key=((side*6+ws.obs[i])*4+ctx)*4+base;
        ws.errors[i]=s[i]=='N'?1.:rates[key*6+mate*3+dist];
        count+=weak[i+5]-weak[i-4];
    }
    ws.hull.resize(n);
    auto stack=ws.hull.data();int high=0;
    for(int i=first;i<stop;++i){
        double cost=ws.errors[i];
        if(i<m.r)budget+=cost;
        int len=1;double price=cost;
        while(high&&stack[high-1].price>=price){
            const auto& prev=stack[--high];
            len+=prev.len;cost+=prev.sum;
            price=cost/len;
        }
        stack[high++]={cost,price,len};
    }
    int end=first;
    for(int i=0;i<high;++i){
        end+=stack[i].len;
        v.push_back({row,end,stack[i].len,stack[i].sum});
    }
}
