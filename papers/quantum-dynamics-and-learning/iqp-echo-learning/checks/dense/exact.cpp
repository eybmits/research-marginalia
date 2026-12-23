// Calculate the noisy output on a fixed dense circuit by Pauli transfer.
// Singlets in ascending order, then pairs in DESCENDING (higher,lower)
// order. Each pair includes a depolarizing error with total Pauli rate r.
// Compile with -O3 -std=c++17. Inputs: m string_of_octal_digits effective_r.
// Rows are output as TEXT using y=0,...,2^m-1. See learn.py for experiments.
#include <vector>
#include <cassert>
#include <string>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace std;
void walsh(vector<double>& a){
    int n=int(a.size());
    for(int h=1;h<n;h*=2)for(int j=0;j<n;j+=2*h)for(int i=j;i<j+h;i++){
        double x=a[i],y=a[i+h];a[i]=x+y;a[i+h]=x-y;
    }
}
int main(){
    cout<<setprecision(17);
    string digits;int m;double r;
    while(cin>>m>>digits>>r) {
        if(m<2||m>16||r<0||r>1||digits.size()!=size_t(m*(m+1)/2))return 1;
        const int D=1<<m;
        double eta=1.-16*r/15;
        vector<double> c(D),s(D),a(D),out(D);
        int k=0;
        auto put=[&](int mask){
            int d=digits[k++]-'0';
            assert(d>=0&&d<=7);
            c[mask]=cos(d*M_PI/4);s[mask]=sin(d*M_PI/4);
        };
        for(int i=0;i<m;i++)put(1<<i);
        for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)put((1<<i)|(1<<j));
        for(int u=0;u<D;u++){
            fill(a.begin(),a.end(),0.);
            a[0]=1.;
            double damp=1.;
            for(int j=1;j<m;j++){
                int h=1<<j;
                for(int i=0;i<j;i++){
                    int l=1<<i,mask=h|l;
                    if(u&mask) damp*=eta;
                    if(u&mask && (u&mask)!=mask) {
                        for(int v=0;v<h;v++){
                            double x=a[v],y=a[v^mask],ss=__builtin_parity(v&u)?-s[mask]:s[mask];
                            a[v]=c[mask]*x-ss*y;
                            a[v^mask]=ss*x+c[mask]*y;
                        }
                    } else if((u&mask)==0) {
                        for(int v=h;v<2*h;v++) a[v]*=eta;
                        for(int b=l;b<h;b+=2*l)for(int v=b;v<b+l;v++)a[v]*=eta;
                    }
                }
            }
            // Only coefficients with z subset u can close on singleton gates.
            double ans=0.;
            for(int v=u;;v=(v-1)&u){
                double x=a[v];
                if(x!=0) {
                    for(int t=u;t;t&=t-1){
                        int w=t&-t;
                        x*=(w&v)?s[w]:c[w];
                    }
                    ans+=((__builtin_popcount(v)+1)/2)%2?-x:x;
                }
                if(v==0)break;
            }
            out[u]=damp*ans;
        }
        walsh(out);
        for(int i=0;i<D;i++)cout<<out[i]/D<<(i==D-1?'\n':' ');
        cout.flush();
    }
}
