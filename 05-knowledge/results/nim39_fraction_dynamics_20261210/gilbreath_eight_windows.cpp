// Two packet tests for Gilbreath winners. See GILBREATH-EIGHT-WINDOWS.md.
#include <primesieve.hpp>
#include <numeric>
#include <atomic>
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
struct Stats { int depth=0; U span=0; };
void break3(U x,int r,Stats& st) {
    primesieve::iterator it(x);
    U p=it.next_prime();
    int n=r+64;
    vector<uint16_t> g(n);
    bool odd=false;
    for(int j=0;j<n;++j) {
        U q=it.next_prime(), h=(q-p)/2;
        check(h>0 && h<=65535);
        g[j]=h; p=q;
        if(j>=r && ((g[j]^g[j-r])&1))odd=true;
    }
    check(odd);
    st.span=max(st.span,p-x);
    // Binary by row r, with a nonzero cell there from the parity endpoints.
    for(int d=0;d<=r;++d) {
        if(d%16==0) {
            unsigned peak=0;
            for(int i=0;i<n;++i)peak|=g[i];
            if(peak<=1){st.depth=max(st.depth,d);return;}
        }
        for(int i=0;i<n-1;++i)g[i]=abs(int(g[i])-int(g[i+1]));
        --n;
    }
    abort();
}

int minrank(int *f,int n) {
    int ans=8;
    int row[512]{};
    for(int i=0;i<n-3;++i)row[i]=f[i]^f[i+1]^f[i+2]^f[i+3];
    for(int a=0;a<8;++a) {
        unsigned pivot[8]{};
        int rank=0;
        for(int i=a;i+8<=n-3;i+=8) {
            unsigned word=0;
            for(int j=0;j<8;++j) word|=row[i+j]<<j;
            while(word) {
                int k=__builtin_ctz(word);
                if(!pivot[k]){pivot[k]=word;++rank;break;}
                word^=pivot[k];
            }
            if(rank>=6)break;
        }
        ans=min(ans,rank);
    }
    return ans;
}
int gcd64(int *g,int n) {
    int w[512];
    copy(g,g+n,w);
    for(int i=0;i<64;++i) {
        --n;
        for(int j=0;j<n;++j)w[j]=abs(w[j]-w[j+1]);
    }
    int r=0;
    for(int j=0;j<n;++j) r=gcd(r,w[j]);
    return r;
}
U local(U x,U margin) {
    int n=0,f[512],g[512];
    U last=0;
    for(U p=x|1;p<=x+margin;p+=2) {
        if(!isprime(p))continue;
        if(n)g[n-1]=int((p-last)/2);
        f[n++]=(p>>1)&1;
        last=p;
        if(n>=80 && n%16==0 && gcd64(g,n-1)==1 && minrank(f,n)>=6)
            return p-x;
        if(n==512)break;
    }
    fprintf(stderr,"local failure %llu %llu %d\n",x,margin,n);
    abort();
}

int main(int argc,char **argv) {
    check(argc==5);
    int start=atoi(argv[1]),end=atoi(argv[2]),jobs=atoi(argv[3]),mode=atoi(argv[4]);
    check(0<=start && start<=end && end<13 && jobs>0 && jobs<=8 && (mode==0 || mode==1));
    for(int i=start;i<=end;++i) {
        int e=ex[i],t=min({e-5,e/2+6,28}),R=1<<t;
        U a=U(R)*(34*t/100),b=(1ULL<<e)*(34*e/100);
        U span=mode?b:a,margin=mode?b/3:min(a/3,16384ULL),step=span-margin;
        U count=(X[i]-3)/step+1;
        vector<thread> pool;
        vector<Stats> stats(jobs);
        atomic<U> next{0};
        for(int j=0;j<jobs;++j)pool.emplace_back([&,j]{
            Stats st;
            for(;;) {
                U id=next++;
                if(id>=count)break;
                U x=3+id*step;
                if(mode)break3(x,R,st);
                else st.span=max(st.span,local(x,margin));
                check(st.span<=margin);
            }
            stats[j]=st;
        });
        for(auto &w:pool)w.join();
        Stats all;
        for(auto st:stats){all.span=max(all.span,st.span);all.depth=max(all.depth,st.depth);}
        printf("%s %d %d %llu %llu %llu %llu %d\n",mode?"big":"local",e,t,X[i],count,margin,all.span,all.depth);
        fflush(stdout);
    }
}
