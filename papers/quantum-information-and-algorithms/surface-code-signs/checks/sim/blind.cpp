// Joint error risk for an observer who only knows a spread, not each angle.
// Input d phi theta relative_spread frame bg control then a line for next case.
// Physical angles are independently uniform in [(1-s)theta,(1+s)theta].
// Angle averaging is exact: the centered uncertainty is a Pauli dephasing.
#include <map>
#include <limits>
#include <string>
#define main walsh_unused_main
#include "walsh.cpp"
#undef main
using namespace std;
struct Model {double phase=0., common=0., raw=0.;};
// phase is coherent nominal angle, common = log of stochastic spin bias
// raw = log of product of twirled nominal spin biases, in addition to common.
static double sinc(double x){return x==0.?1.:sin(x)/x;}
static void convolve(V& x,V& work,const map<U,double>& log_factors,bool source=false){
    fill(work.begin(),work.end(),0.);
    for(const auto &[mask,f]:log_factors) {
        work[0]+=.5*f; work[mask]-=.5*f;
    }
    U n=x.size();
    had(work.data(),n);
    if(!source)had(x.data(),n);
    for(U i=0;i<n;i++)x[i]=(source?1.:x[i])*exp(work[i])/n;
    had(x.data(),n);
}
vector<int> costs(const map<U,double>& weights,U n){
    // Exact minimum-weight subset for EVERY combined syndrome and logical bit.
    // Log odds quantized to 1e-5. A basis of masks attains any reachable vector.
    const int inf=1000000000;
    vector<int> out(n,inf);
    out[0]=0;
    for(auto [m,ell]:weights){
        if(!m || ell>=0.)continue;
        int penalty=lround(1.e5*log((1+exp(ell))/(-expm1(ell))));
        U top=1u<<(31-__builtin_clz(m)),rest=m^top;
        for(U base=0;base<n;base+=2*top) {
            for(U i=0;i<top;i++){
                U a=base+i,b=base+top+(rest^i);
                int x=out[a],y=out[b];
                out[a]=min(x,y+penalty);out[b]=min(y,x+penalty);
            }
        }
    }
    return out;
}
static void run(int d,double p,double t,double spread,bool frame,double bg,double control){
    Code c(d);U n=c.N;
    vector<int> s(d*d);
    map<U,Model> model;
    for(int x=0;x<d;x++) for(int y=0;y<d;y++)s[x*d+y]=(frame&&(x+1)*y%2?-1:1);
    auto add=[&](U mask,double angle,double noise){
        if(!mask) return;
        Model& v=model[mask];
        v.phase+=angle;
        v.common+=log(sinc(2*angle*spread))+noise;
        v.raw+=log(cos(2*angle));
    };
    for(int x=0;x<d;x++)for(int y=0;y<d;y++){
        U i=x*d+y;
        add(c.incidence[i],s[i]*p,log1p(-2*bg)+(s[i]<0?2*log1p(-2*control):0.));
        for(U j:{i+1,i+U(d)}){
            if(j==i+1&&y==d-1)continue;
            if(j>=U(d*d))continue;
            add(c.incidence[i]^c.incidence[j],s[i]*s[j]*t,0.);
        }
    }
    V actual(n),tmp(n);
    map<U,double> noise,raw,merged;
    for(auto& [mask,v]:model){
        actual[mask]=v.phase;
        raw[mask]=v.raw+v.common;
        merged[mask]=log(cos(2*v.phase))+v.common;
        if(v.common)noise[mask]=v.common;
    }
    had(actual.data(),n);
    for(U i=0;i<n;i++){
        double x=actual[i];
        tmp[i]=sin(x)/n; actual[i]=cos(x)/n;
    }
    had(actual.data(),n);had(tmp.data(),n);
    for(U i=0;i<n;i++)actual[i]=actual[i]*actual[i]+tmp[i]*tmp[i];
    if(!noise.empty())convolve(actual,tmp,noise);
    Total mass,neg,opt;
    for(U i=0;i<n/2;i++){
        double x=actual[i],y=actual[i+n/2];
        mass+=x+y;neg+=min(0.,x)+min(0.,y);opt+=min(x,y);
    }
    assert(abs(mass.value-1)<1e-9&&neg.value> -1.e-9);
    auto write=[&](string name,auto diff){
        Total exact,mincost,worst,tw;
        for(U i=0;i<n/2;i++){
            double a=actual[i],b=actual[i+n/2],l=diff(i,i+n/2);
            if(l==0.){
                mincost+=min(a,b);worst+=max(a,b);exact+=.5*(a+b);
                tw+=a+b;
            }
            else{
                double fail=l>0?b:a;
                exact+=fail;mincost+=fail;worst+=fail;
            }
        }
        cout<<setprecision(16)<<d<<","<<p<<","<<t<<","<<spread<<","<<frame<<","<<bg<<","<<control<<","<<name<<","<<opt.value<<","<<exact.value<<","<<mincost.value<<","<<worst.value<<","<<tw.value<<","<<neg.value<<"\n"<<flush;
    };
    for(int kind=0;kind<2;kind++){
        const auto& weights=kind?merged:raw;
        string name=kind?"merged":"raw";
        auto cost=costs(weights,n);
        write(name+"_min",[&](U i,U j){return cost[j]-cost[i];});
        vector<int>().swap(cost);
        // Positive probability propagation. Avoid global roundoff from an
        // inverse Walsh transform when deciding on two tiny probabilities.
        fill(tmp.begin(),tmp.end(),0.);tmp[0]=1.;
        for(auto [m,ell]:weights){
            if(!m || ell>=0.)continue;
            double q=-.5*expm1(ell);
            U top=1u<<(31-__builtin_clz(m)),rest=m^top;
            for(U base=0;base<n;base+=2*top)for(U i=0;i<top;i++){
                U a=base+i,b=base+top+(rest^i);
                double x=tmp[a],y=tmp[b];
                tmp[a]=x*(1-q)+y*q;tmp[b]=x*q+y*(1-q);
            }
        }
        write(name+"_sum",[&](U i,U j){return abs(tmp[i]-tmp[j])<=1.e-11*(tmp[i]+tmp[j])?0.:tmp[i]-tmp[j];});
    }
}
int main(){
    cout<<"d,phi,theta,spread,pattern,background_z,control_z,model,opt,failure,best_tie,worst_tie,tie_mass,negative_mass\n";
    int d,x;double p,t,s,b,c;
    while(cin>>d>>p>>t>>s>>x>>b>>c){
        assert(d>1&&d<=7&&d%2==1&&(x==0||x==1));
        run(d,p,t,s,x,b,c);
    }
}
