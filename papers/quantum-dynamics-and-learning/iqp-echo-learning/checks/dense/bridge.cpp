// Orthogonal Pauli-path diagnostic. This samples SECOND MOMENTS over the
// random circuit ensemble. It does NOT generate quantum measurement records.
// All singleton gates first, then all pairs in lexicographic or round-robin order.
// Only pair gates are noisy in this particular diagnostic.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;

using Bits=vector<unsigned char>;
struct RNG{
    mt19937_64 g;
    uint64_t r=0;
    int avail=0;
    explicit RNG(uint64_t seed):g(seed){}
    int bit(){
        if(!avail){r=g();avail=64;}
        int b=r&1;r>>=1;--avail;
        return b;
    }
};
vector<pair<int,int>> pairs_for(int m,string order){
    vector<pair<int,int>> p;
    if(order=="lex"){
        for(int i=0;i<m;i++) for(int j=i+1;j<m;j++)p.emplace_back(i,j);
    }else if(order=="round"){
        int n=(m+1)/2*2;
        vector<int>a(n); iota(a.begin(),a.end(),0);
        for(int t=0;t<n-1;t++){
            for(int i=0;i<n/2;i++) {
                int x=a[i],y=a[n-1-i];
                if(x<m && y<m) p.emplace_back(min(x,y),max(x,y));
            }
            rotate(a.begin()+1,a.end()-1,a.end());
        }
    }else{cerr<<"order must be lex or round\n";exit(1);}
    assert(p.size()==size_t(m)*(m-1)/2);
    vector<pair<int,int>> q=p;
    sort(q.begin(),q.end());
    assert(adjacent_find(q.begin(),q.end())==q.end());
    return p;
}
struct Summary{
    double s1=0,s2=0,e=0,e2=0,var2=0;
    void put(double x,bool live){
        if(!live)return; // u=0 makes no contribution to centred quantities
        s1+=x;s2+=x*x;
        double y=(x-1)*(x-1);
        e+=y;e2+=y*y;var2+=x*x*x*x;
    }
};
int main(int argc,char**argv){
    if(argc!=5){cerr<<"usage: bridge m draws seed order\n";return 1;}
    int m=atoi(argv[1]), trials=atoi(argv[2]);
    int seed=atoi(argv[3])+m*1009;
    string order=argv[4]; if(order=="round")seed+=182771;
    auto pairs=pairs_for(m,order);
    const int n=int(pairs.size());
    const double p=.5*log(double(m))/n;
    const double loga=n*log1p(-p);
    const double logd=log1p(-16*p/15),logb=log1p(-2*p);
    RNG rng(seed);
    Bits u(m),z(m),need(m);
    vector<Summary> res(4);
    for(int t=0;t<trials;t++){
        int h=0;
        for(int i=0;i<m;i++){u[i]=rng.bit();h+=u[i];}
        if(!h)continue;
        fill(z.begin(),z.end(),0);
        // For each vertex outside u its final incident crossing is forced by
        // closure. All other crossing choices can be made independently.
        vector<int> left(m,h);
        int nd=0,nx=0,nxx=0;
        for(auto it=pairs.rbegin();it!=pairs.rend();++it) {
            const int i=it->first,j=it->second;
            nd+=(u[i]|u[j]|z[i]|z[j]); nx+=z[i]; nxx+=z[i]^z[j];
            if(u[i]!=u[j]){
                int v=u[i]?j:i;
                int b=(--left[v]==0)?z[v]:rng.bit();
                z[i]^=b;z[j]^=b;
            }
        }
        // Singletons are the last steps in reversed order and force the rest.
        for(int i=0;i<m;i++)assert(u[i]||!z[i]);
        res[0].put(exp(nd*logd-loga),true);
        res[1].put(exp(nx*logb-loga),true);
        res[2].put(exp(nxx*logb-loga),true);
        res[3].put(exp(h*(m-h)*logb-loga),true);
    }
    cout<<setprecision(15);
    string names[4]={"depolarizing","X_lower","XX","ZZ"};
    for(int j=0;j<4;j++) {
        const auto&r=res[j];
        const double err=r.e/trials, chi=r.s2/trials;
        auto se=[&](double v,double v2){return sqrt(max(0.,(v2/trials-v*v)/(trials-1)));};
        cout<<m<<","<<order<<","<<names[j]<<","<<p<<","<<exp(loga)<<","<<trials
            <<","<<seed<<","<<r.s1/trials<<","<<chi<<","<<se(chi,r.var2)<<","
            <<err<<","<<se(err,r.e2)<<","<<sqrt(err)<<"\n";
    }
}
