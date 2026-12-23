// Calibrated dense IQP readout experiment. No external dependencies.
// clang++ -O3 -std=c++17 dense/batch.cpp -o build/batch
// build/batch m programs virtual_batches seed > results/....csv
// "programs" exact statevector runs. Virtual batches Monte Carlo under fair U.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <complex>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>
using namespace std;
using u64=uint64_t;
using z64=complex<double>;
const double pi=acos(-1.0);

template<class T> void walsh(vector<T>& a) {
    const size_t n=a.size();
    for(size_t h=1;h<n;h*=2) {
        for(size_t i=0;i<n;i+=2*h) {
            for(size_t j=i;j<i+h;j++) {
                const T x=a[j], y=a[j+h];
                a[j]=x+y; a[j+h]=x-y;
            }
        }
    }
}
int hw(unsigned x){return __builtin_popcount(x);}
struct Gate {
    unsigned mask;
    int k;
};
struct Circuit {
    int m;
    size_t n;
    vector<Gate> gates;
    bool spanning;
    string labels;
    Circuit(int m,u64 seed):m(m),n(1ull<<m) {
        mt19937_64 gen(seed);
        vector<unsigned> b(m);
        int rank=0;
        auto add=[&](unsigned mask) {
            int k=int(gen() & 7);
            gates.push_back({mask,k});
            labels.push_back('0'+k);
            if(k%4==2) {
                unsigned v=mask;
                while(v) {
                    int i=__builtin_ctz(v);
                    if(!b[i]) {b[i]=v;rank++;break;}
                    v^=b[i];
                }
            }
        };
        for(int i=0;i<m;i++) add(1u<<i);
        for(int i=0;i<m;i++) for(int j=i+1;j<m;j++) add((1u<<i)+(1u<<j));
        spanning=(rank==m);
    }
    vector<double> law() const {
        vector<int> powers(n);
        for(auto g:gates) powers[g.mask]+=g.k;
        walsh(powers);
        vector<z64> amp(n);
        z64 roots[16];
        for(int i=0;i<16;i++) roots[i]=polar(1.,i*pi/8);
        for(size_t i=0;i<n;i++) amp[i]=roots[unsigned(powers[i])&15u];
        vector<int>().swap(powers);
        walsh(amp);
        vector<double> t(n);
        for(size_t i=0;i<n;i++) t[i]=norm(amp[i])/n;
        return t; // 2^m times the probabilities
    }
    double tv_twin(const vector<double>& t) const {
        if(spanning) {
            double e=0;
            for(double x:t) e+=max(0.,1.-x);
            return e/n;
        }
        vector<double> r(n,1.);
        for(auto g:gates) {
            if(g.k==0) continue;
            const double b=cos(g.k*pi/4);
            for(unsigned j=0;j<n;j++)
                if(hw(j&g.mask)%2) r[j]*=b;
        }
        walsh(r);
        double e=0;
        for(size_t j=0;j<n;j++) e+=abs(t[j]-r[j]);
        return e/(2*n);
    }
};
struct Score {
    double tv,chi2,third,fourth,largest,small,mass;
    int first;
};
Score inspect(const vector<double>& t,vector<double>& spec) {
    size_t n=t.size();
    long double tv=0,chi2=0,mu3=0,mu4=0,mass=0;
    for(double x:t) {
        assert(x>-1e-8 && isfinite(x));
        tv+=max(0.,1.-x);chi2+=(x-1)*(x-1);
        mu3+=x*x*x;mu4+=x*x*x*x;mass+=x;
    }
    spec=t;walsh(spec);
    double largest=0,small=0;int first=99;
    for(unsigned u=0;u<n;u++) {
        spec[u]/=n;
        if(!u) continue;
        double x=abs(spec[u]);
        largest=max(x,largest);
        if(hw(u)<=2) small=max(x,small);
        if(x>1e-11) first=min(first,hw(u));
    }
    assert(abs(double(mass/n)-1)<1e-9);
    return {double(tv/n),double(chi2/n),double(mu3/n),double(mu4/n),
            largest,small,double(mass/n),first};
}

int main(int argc,char** argv){
    if(argc!=5){cerr<<"Usage: batch m programs virtual_batches seed\n";return 1;}
    int m=atoi(argv[1]),runs=atoi(argv[2]),trials=atoi(argv[3]);
    u64 seed=strtoull(argv[4],nullptr,10);
    if(m<4||m>24||runs<1||trials<2) return 1;
    cout<<setprecision(15);
    cout<<"m,seed,program,twin_fair_span,tv_twin,parity_max,parity_1_2,first_weight,mass_error,tv0,chi2,mu3,mu4,noise,q,collision,tv_one,chi2_noisy,mu4_normalized,k,trials,tv_batch,mc_se,prediction\n";
    for(int r=0;r<runs;r++){
        u64 s=seed+u64(m)*1000+r;
        Circuit a(m,s);
        const size_t n=a.n;
        vector<double> t=a.law();
        const double twin=a.tv_twin(t);
        vector<double> spec;
        Score sc=inspect(t,spec);
        if(a.spanning) assert(abs(sc.tv-twin)<1e-10);
        mt19937_64 gen(s+5000000);
        const double q_match=(1.-sqrt(2.*pow(1./m,1./m)-1.))/2;
        for(int mode=0;mode<2;mode++) {
            double q=mode?q_match:0;
            const double collision=mode?pow((1.-q)*(1.-q)+q*q,m):1./m;
            vector<double> hat(m+1);
            for(int w=0;w<=m;w++) hat[w]=mode?pow(1.-2*q,w):1.-2.*w/m;
            for(unsigned u=0;u<n;u++) t[u]=spec[u]*hat[hw(u)];
            walsh(t);
            long double sum=0,v=0,z4=0;
            for(double& x:t) {
                assert(x>=-1e-9);
                double z=(x-1)/sqrt(collision);
                sum+=max(0.,1-x);v+=(x-1)*(x-1);z4+=z*z*z*z;
                x=(x>0)?log(x):-INFINITY;
            }
            vector<int> sizes{max(2,m/4),m/2,m,2*m,4*m,8*m};
            sizes.erase(unique(sizes.begin(),sizes.end()),sizes.end());
            vector<double> logs(trials);
            int k0=0;
            for(int k:sizes) {
                double mean=0,ss=0;
                for(int l=0;l<trials;l++) {
                    double y=logs[l];
                    for(int i=k0;i<k;i++) y+=t[gen()&(n-1)];
                    logs[l]=y;
                    double val=y<0?-expm1(y):0.;
                    mean+=val;ss+=val*val;
                }
                k0=k;mean/=trials;
                double se=sqrt(max(0.,ss/trials-mean*mean)/(trials-1));
                double pred=erf(sqrt(k*collision/8));
                cout<<m<<","<<s<<","<<a.labels<<","<<int(a.spanning)<<","<<twin<<","
                    <<sc.largest<<","<<sc.small<<","<<sc.first<<","<<abs(sc.mass-1)<<","
                    <<sc.tv<<","<<sc.chi2<<","<<sc.third<<","<<sc.fourth<<","
                    <<(mode?"independent":"one_flip")<<","<<q<<","<<collision<<","
                    <<double(sum/n)<<","<<double(v/n)<<","<<double(z4/n)<<","
                    <<k<<","<<trials<<","<<mean<<","<<se<<","<<pred<<"\n";
            }
        }
        cout.flush();
    }
}
