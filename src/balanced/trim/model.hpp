#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
#include <fstream>
#include <iostream>
using namespace std;
void check(bool v){if(!v)throw runtime_error("invalid input");}
struct Mate{
    int a,l,r;
    string s,q; vector<unsigned char> evidence;
    int qual(int i)const{return s[i]=='N'?0:q[i]-33;}
};
struct Row{string id;Mate read[2];};
#include "neighbors.inc"
vector<Row> read_data(const string &fn) {
    ifstream f(fn);check(bool(f));vector<Row> rows;Row t;
    while(f>>t.id){
        for(auto &m:t.read){
            check(bool(f>>m.a>>m.l>>m.r>>m.s>>m.q));
            check(m.l>=0 && m.l<m.r && m.r<=int(m.s.size()) && m.s.size()==m.q.size());
            for(unsigned char c:m.q)check(c>=33&&c<=126);
        }
        rows.push_back(t);
    }
    check(f.eof()&&!rows.empty());support(rows);return rows;
}
struct Cell{long n=0,e=0;};
using Key=array<int,7>;
Key features(const Mate& m,int mate,int i){
    int weak=0;
    for(int j=max(i-4,0);j<=min(int(m.q.size())-1,i+4);j++)
        weak+=j!=i && m.qual(j)<20;
    int context=weak==0?0:weak==1?1:weak<=3?2:3;
    int end=min(i,int(m.q.size())-1-i);
    int d=end<5?0:end<20?1:2;
    int b=(m.s[i]>>1)&3;
    int z=m.qual(i);
    // Each child has one parent, independently of names, library and read order.
    int side=z*2+(i>=m.r);
    int obs=side*6+m.evidence[i];int nb=obs*4+context;
    int c=nb*4+b;
    return {z,side,obs,nb,c,c*2+mate,(c*2+mate)*3+d};
}
struct Model {
    array<vector<Cell>,7> counts;
    array<vector<double>,7> table;
    Model(){int sizes[]={94,188,1128,4512,18048,36096,108288};
        for(int i=0;i<7;i++) counts[i].resize(sizes[i]);}
    static double phred(int q){return pow(10.,-max(q,3)/10.);}
    void add(Key k,bool bad){
        for(int i=0;i<7;i++){auto&c=counts[i][k[i]];c.n++;c.e+=bad;}
    }
    void save(const string& path){
        ofstream f(path);for(auto&v:counts)for(auto&c:v) f<<c.n<<" "<<c.e<<"\n";f.close();check(bool(f));
    }
    void load(const string&path){
        ifstream f(path);int radix[]={1,2,6,4,4,2,3};
        for(int i=0;i<7;i++){
            int j=0;
            for(auto&c:counts[i]){
                check(bool(f>>c.n>>c.e)&&c.n>=c.e&&c.e>=0);
                double prior=i?table[i-1][j/radix[i]]:phred(j);
                // Beta pseudo-count of one expected error, bounded for extreme quality.
                double N=min(10000.,max(20.,1./max(prior,1.e-12)));
                table[i].push_back((c.e+prior*N)/(c.n+N));
                ++j;
            }
        }
    }
    double prob(const Mate&m,int mate,int i)const{
        if(m.s[i]=='N')return 1.;
        return table[6][features(m,mate,i).back()];
    }
};
