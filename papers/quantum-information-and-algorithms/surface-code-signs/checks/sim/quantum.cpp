// Independent check via the stabilizer-orbit phase polynomial and Walsh transform.
// No calls to the transition code or the Python incidence implementation.
// Usage: c++ -std=c++17 -O3 sim/quantum.cpp -o build/quantum
// stdin: d phi theta relative_spread seed pattern background_Z per_control_Z
// pattern 0 ordinary, 1 all-negative stabilizers, 2 random Pauli pattern (seeded)
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;
using U=uint32_t;
using V=vector<double>;

struct Total {
    double value=0., residual=0.;
    void operator+=(double a){double y=a-residual,z=value+y;residual=(z-value)-y;value=z;}
};
// SplitMix for repeatable test points. No external dependencies.
struct RNG {
    uint64_t z;
    double symmetric(){
        uint64_t x=(z+=0x9e3779b97f4a7c15ULL);
        x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
        x=(x^(x>>27))*0x94d049bb133111ebULL;
        return double((x^(x>>31))>>11)*(1./4503599627370496.)-1.;
    }
};
static void combine(double* x,U n){
    U h=n/2;
    for(U i=0;i<h;i++){
        double a=x[i],b=x[i+h];
        x[i]=a+b;x[i+h]=a-b;
    }
}
static void had(double* x,U n){
    if(n<=4096){
        for(U m=2;m<=n;m*=2)for(U i=0;i<n;i+=m) combine(x+i,m);
    }else{
        had(x,n/2);had(x+n/2,n/2);combine(x,n);
    }
}
struct Code {
    int d,n;
    U N;
    vector<U> incidence;
    Code(int d):d(d),n((d*d+1)/2),N(U(1)<<n),incidence(d*d,0) {
        for(int x=0;x<d;x++) for(int y=0;y<d;y++){
            U m=x==0 ? N/2 : 0;
            for(int u : {x-1,x}) for(int v:{y-1,y}) {
                if(u<0 || u>=d-1 || (u+v)%2) continue;
                int f=u*((d+1)/2)+(v+1)/2;
                m|=1u<<f;
            }
            incidence[x*d+y]=m;
        }
    }
    void run(double phi,double theta,double spread,uint64_t seed,int pattern,double bg,double control) const {
        vector<int> s(d*d,1);
        RNG rng{seed}, random_sign{seed^928332u};
        for(int x=0;x<d;x++) for(int y=0;y<d;y++){
            if(pattern==1) s[x*d+y]=((x+1)*y)%2 ? -1:1;
            if(pattern==2) s[x*d+y]=random_sign.symmetric()>0.?1:-1;
        }
        V energy(N,0.);
        for(int x=0;x<d;x++) for(int y=0;y<d;y++){
            U i=x*d+y;
            energy[incidence[i]]+=phi*s[i]*(1.+spread*rng.symmetric());
            auto addpair=[&](U j){
                energy[incidence[i]^incidence[j]]+=theta*s[i]*s[j]*(1.+spread*rng.symmetric());
            };
            if(x+1<d)addpair(i+d);
            if(y+1<d)addpair(i+1);
        }
        energy[0]=0.;  // discard a scalar phase only
        had(energy.data(),N);
        V imag(N);
        for(U i=0;i<N;i++){
            double a=energy[i];
            imag[i]=sin(a)/N;energy[i]=cos(a)/N;
        }
        had(energy.data(),N);had(imag.data(),N);
        Total unrestricted,flag0,flag1;
        if(!bg&&!control){
            for(U i=0;i<N/2;i++){
                double a=energy[i],b=energy[i+N/2],s0=imag[i],s1=imag[i+N/2];
                double u=hypot(a+b,s0+s1),v=hypot(a-b,s0-s1);
                unrestricted+=.25*(u-v)*(u-v);
                if(__builtin_parity(i)){flag0+=u*u;flag1+=v*v;}
            }
        }
        for(U i=0;i<N;i++)energy[i]=energy[i]*energy[i]+imag[i]*imag[i];
        if(bg>0. || (control>0.&&pattern!=0)){
            // Every physical single-site Z causes the incidence mask.
            // Noise at the two frame changes is independent.
            fill(imag.begin(),imag.end(),0.);
            for(int i=0;i<d*d;i++){
                double logbias=log1p(-2*bg)+(s[i]<0 ? 2*log1p(-2*control):0.);
                imag[0]+=.5*logbias;imag[incidence[i]]-=.5*logbias;
            }
            had(imag.data(),N);had(energy.data(),N);
            for(U i=0;i<N;i++)energy[i]*=exp(imag[i])/N;
            had(energy.data(),N);
        }
        Total mass, risk,negative;
        for(U i=0;i<N/2;i++){
            double x=energy[i],y=energy[i+N/2];
            risk+=min(x,y);mass+=x+y;negative+=min(x,0.)+min(y,0.);
        }
        if(abs(mass.value-1)>2e-10||negative.value< -2e-10)abort();
        cout<<setprecision(16)<<d<<","<<phi<<","<<theta<<","<<spread<<","<<seed<<","<<pattern<<","<<bg<<","<<control<<","<<risk.value<<","<<mass.value-1<<","<<negative.value;
        if(!bg&&!control)cout<<","<<unrestricted.value<<","<<flag0.value<<","<<flag1.value;
        else cout<<",,,";
        cout<<"\n"<<flush;
    }
};
int main(){
    cout<<"d,phi,theta,spread,seed,pattern,background_z,control_z,opt,mass_error,negative_mass,unrestricted,podd0,podd1\n";
    int d,f;
    double phi,t,s,bg,c;
    uint64_t seed;
    while(cin>>d>>phi>>t>>s>>seed>>f>>bg>>c){
        if(d>7||d<3||d%2!=1||f<0||f>2||bg<0||c<0||bg>=.5||c>=.5)return 2;
        Code(d).run(phi,t,s,seed,f,bg,c);
    }
    return 0;
}
