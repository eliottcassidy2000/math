// Rule out the two-mod-five first differences in long prime packets.
// Primality routine adapted from 04-computation/experiments/gilbreath_six_sparse_grids.cpp.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
#include <array>
using namespace std;
using U = unsigned long long;
using L = __uint128_t;
const vector<int> primes{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,
                         59,61,67,71,73,79,83,89,97,101,103,107,109,113};
void check(bool x) { if(!x) abort(); }
int bit(U a,U b) { return ((b-a)>>1)&1; }
// Deterministic on the stated range by the first 12 prime bases.
bool isprime(U n) {
    if(n<=2||!(n&1))return n==2;
    for(int i=1;i<30;++i) if(n%primes[i]==0)return n==U(primes[i]);
    U inv=1;
    for(int i=0;i<6;++i)inv*=2-n*inv;
    auto mul=[&](U a,U b)->U{
        L t=L(a)*b;
        U m=U(t)*(-inv);
        U z=(t+L(m)*n)>>64;
        return z<n?z:z-n;
    };
    const int s=__builtin_ctzll(n-1);
    const U d=(n-1)>>s, one=(L(1)<<64)%n;
    for(int i=0;i<12;++i) {
        U a=primes[i]*one%n, v=a;
        for(int k=62-__builtin_clzll(d);k>=0;--k) {
            v=mul(v,v);
            if((d>>k)&1)v=mul(v,a);
        }
        if(v==one||v==n-one)continue;
        int k=1;
        for(;k<s;++k){v=mul(v,v);if(v==n-one)break;}
        if(k==s)return false;
    }
    return true;
}

constexpr U X[]={34136099,645155309,11891268463,215187847783,1870358526871,
 16149760533493,67756520645549,283634652716567,579863159340599,1184895616862051,
 2420094683001907,4940729268330797,10000000000000000};
constexpr int ex[]={17,21,25,29,33,36,39,41,43,44,45,46,47};

U test(U x) {
    U last=0;
    int g=-1;
    for(U p=x|1;p<=x+4096;p+=2) {
        if(!isprime(p))continue;
        if(last) {
            int h=int((p-last)/2);
            if(g>=0 && abs(h-g)%5!=2)return p-x;
            g=h;
        }
        last=p;
    }
    fprintf(stderr,"failure at %llu\n",x);
    abort();
}

int main(int argc,char **argv) {
    int jobs=argc==2?atoi(argv[1]):4;
    check(jobs>0 && jobs<=8);
    // A packet is owned by the band containing its first prime.
    // A grid from that band's left endpoint covers all possible starts.
    for(int i=0;i<13;++i) {
        int t=ex[i]/2+3;
        U R=1ULL<<t;
        U factor=t>=26?10:t>=24?9:34*t/100;
        U L=R*factor-4096;
        U start=i==0?3:X[i-1]+1;
        U count=(X[i]-start+L-1)/L+1;
        vector<U> peaks(jobs);
        vector<thread> workers;
        for(int j=0;j<jobs;++j)workers.emplace_back([&,j]{
            U m=0;
            for(U h=j;h<count;h+=jobs)m=max(m,test(start+h*L));
            peaks[j]=m;
        });
        for(auto &w:workers)w.join();
        printf("%d %d %llu %llu %llu\n",ex[i],t,L,count,*max_element(peaks.begin(),peaks.end()));
        fflush(stdout);
    }
}
