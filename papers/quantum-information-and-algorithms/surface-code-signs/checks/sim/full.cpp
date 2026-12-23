// Exhaustive logical-sector probability vectors. Each index packs the syndrome
// in low-order bits and the logical X flip as its most significant bit.
// Compile: c++ -std=c++17 -O3 full.cpp -o full
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <map>
#include <iomanip>
using namespace std;

using I=uint32_t;
using Real=double;
using Vec=vector<Real>;

struct Pulse {I mask; double angle;};
struct Task{
   int n;
   vector<Pulse> physical,merged;
   string label;
};

template<class T> void update(vector<T>& a, I mask,T p0,T p1){
    if (!mask) return;
    const I half=mask&(-mask), extra=mask^half;
    const I N=(I)a.size();
    if (half<8){
        // Pair blocks by highest nonzero bit instead. Xor may reorder inside a block.
        const I pivot=I(1)<<(31-__builtin_clz(mask)), rest=mask^pivot;
        for(I base=0;base<N;base+=pivot*2){
            T* x=a.data()+base;
            T* y=x+pivot;
            for(I i=0;i<pivot;++i){
                I j=i^rest;
                T b=x[i],c=y[j];
                x[i]=p0*b+p1*c;
                y[j]=p1*b+p0*c;
            }
        }
        return;
    }
    for(I base=0;base<N;base+=2*half){
        T* x=a.data()+base;
        T* y=a.data()+(base^extra)+half;
        for(I j=0;j<half;++j){
            T b=x[j],c=y[j];
            x[j]=p0*b+p1*c;
            y[j]=p1*b+p0*c;
        }
    }
}

Vec coherent(const Task& t){
    using C=complex<Real>;
    vector<C> a(I(1)<<t.n);
    a[0]=1;
    for (auto v:t.merged) update(a,v.mask,C(cos(v.angle)),C(0.,sin(v.angle)));
    Vec p(a.size());
    for (I i=0;i<a.size();i++) p[i]=norm(a[i]);
    return p;
}

// Pair moment inversion. Include the logical outcome as a labelled detector.
// The unobserved constant spin acts as a shared neighbour of field terms.
map<I,double> pairfit(const Task& t,bool restricted){
    int n=t.n;
    vector<Vec> J(n+1,Vec(n+1));
    Vec mu(n,1.);
    for(auto g:t.merged){
      int a=__builtin_ctz(g.mask);
      I rem=g.mask^(I(1)<<a);
      int b=rem?__builtin_ctz(rem):n;
      if(rem&&(rem&(rem-1))) throw runtime_error("Not a pair");
      J[a][b]=J[b][a]=g.angle;
      mu[a]*=cos(2*g.angle); if(b<n)mu[b]*=cos(2*g.angle);
    }
    Vec singles=mu;
    map<I,double> probs;
    for(int a=0;a<n;a++) for(int b=a+1;b<n;b++){
        if(restricted&&J[a][b]==0.) continue;
        double plus=1.,minus=1.;
        for(int k=0;k<=n;k++) if(k!=a&&k!=b){
          plus*=cos(2*(J[a][k]+J[b][k]));
          minus*=cos(2*(J[a][k]-J[b][k]));
        }
        double joint=.5*(plus+minus);
        if(joint<=0.||mu[a]<=0.||mu[b]<=0.) throw runtime_error("outside pair-fit range");
        double s=min(1.,sqrt(mu[a]*mu[b]/joint));
        if(s<1.-1.e-13){
          probs[(I(1)<<a)^(I(1)<<b)]=.5*(1.-s);
          singles[a]/=s; singles[b]/=s;
        }
    }
    for(int a=0;a<n;a++) if(singles[a]<1.-1.e-13)
        probs[I(1)<<a]=(1.-singles[a])/2;
    return probs;
}

Vec stochastic(const Task& t,string model){
    map<I,double> probs;
    bool raw=(model.find("raw")!=string::npos);
    const auto& src=raw?t.physical:t.merged;
    for(auto v:src){
        double x=abs(tan(v.angle));
        double w=x*x;
        if(model.find("root")!=string::npos) w=x;
        auto at=model.find("@");
        if(at!=string::npos) w=pow(x,stod(model.substr(at+1)));
        auto mul=model.find("*");
        if(mul!=string::npos) w*=stod(model.substr(mul+1));
        double q=w/(1+w);
        probs[v.mask]=probs[v.mask]*(1-2*q)+q;
    }
    if(model=="pair"||model=="allpair") probs=pairfit(t,model=="pair");
    Vec p(I(1)<<t.n);
    p[0]=1.;
    for(auto [mask,r]:probs) update(p,mask,1.-r,r);
    return p;
}

struct Acc {
 double v=0.,c=0.;
 void operator+=(double w){ double y=w-c,z=v+y; c=(z-v)-y; v=z; }
 operator double() const { return v; }
};

void score(const Task& t,const Vec& p,const Vec& q,string model){
  I D=(I)(p.size()/2);
  Acc mass,qmass,failure,opt,forecast,tv,wrong,gap,post,near,meanmin;
  bool odds=(model.find("root")!=string::npos);
  for(I i=0;i<D;++i){
    double p0=p[i],p1=p[i+D],q0=q[i],q1=q[i+D];
    mass+=p0+p1;
    qmass+=q0+q1;
    double f=(q1>q0?p0:p1);
    failure+=f;
    opt+=min(p0,p1);
    forecast+=min(q0,q1);
    tv+=(abs(p0-q0)+abs(p1-q1))*.5;
    if((p1>p0)!=(q1>q0)) wrong+=p0+p1;
    if(abs(q1-q0)<1e-10*(q0+q1)) near+=abs(p0-p1);
    if(odds){q0*=q0;q1*=q1;}
    double norm=q0+q1;
    if(norm>0.){
        double x=(p0+p1)/norm;
        post+=abs(p0-x*q0);
        meanmin+=x*min(q0,q1);
    }
    gap+=abs(p0-p1);
  }
  if(abs(mass-1)>1.e-10||abs(qmass-1)>1.e-10) throw runtime_error("Normalization");
  cout<<setprecision(15)<<t.label<<","<<model<<","<<opt<<","<<failure<<","<<forecast<<","<<tv<<","<<wrong<<","<<post<<","<<meanmin<<","<<near<<","<<abs(mass-1)<<"\n"<<flush;
}

int main(int argc,char** argv){
    ios::sync_with_stdio(false);
    cout<<"d,r,theta,model,opt,failure,forecast,tv_sector,disagree,posterior_l1_half,mean_min_post,tie_budget,norm_error\n";
    Task t;
    int a,b;
    while(cin>>t.label>>t.n>>a>>b){
        if(t.n<1||t.n>25||a<0||b<0) throw runtime_error("Bad input");
        t.physical.resize(a);t.merged.resize(b);
        for(auto* seq:{&t.physical,&t.merged}) for(auto& gate:*seq){
            if(!(cin>>gate.mask>>gate.angle)||gate.mask>=(I(1)<<t.n)) throw runtime_error("Bad pulse");
        }
        auto p=coherent(t);
        if(argc>1){
            for(int j=1;j<argc;j++) score(t,p,stochastic(t,argv[j]),argv[j]);
        } else for(auto model:{"raw","merged","root","rawroot"}) score(t,p,stochastic(t,model),model);
    }
}

