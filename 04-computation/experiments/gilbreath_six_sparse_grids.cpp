// Sparse Gilbreath test. Only the 6 -> 4 -> 3 -> 2 first-failure branch.
// See research/gilbreath-six-sparse-grids.md for dependencies and proof.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <thread>
#include <vector>
#include <primecount.hpp>
#include <primesieve.hpp>
using namespace std;
using U = unsigned long long;
using L = __uint128_t;
constexpr U LIMIT=10000000000000000ULL;
const vector<int> primes{2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,
                         59,61,67,71,73,79,83,89,97,101,103,107,109,113};
void check(bool x) { if(!x) abort(); }
int bit(U a,U b) { return ((b-a)>>1)&1; }

U anchor(int e) {
    U n=U(1)<<e;
    U p=primecount::nth_prime(int64_t(n+2));
    primesieve::iterator right(p), left(3);
    U b=right.next_prime(), a=left.next_prime();
    check(b==p && U(primecount::pi(int64_t(p)))==n+2);
    for(int j=0;j<64;++j) {
        U c=left.next_prime(),d=right.next_prime();
        if(bit(a,c)!=bit(b,d)) {
            printf("anchor %d %llu offset %d pairs %llu %llu %llu %llu\n",
                   e,p,j,a,c,b,d);
            return d;
        }
        a=c; b=d;
    }
    abort();
}

void small(U threshold) {
    vector<int> g;
    primesieve::iterator it(3);
    U a=it.next_prime();
    for(U p=it.next_prime();p<=threshold;p=it.next_prime()) {
        g.push_back((p-a)/2); a=p;
    }
    int n=g.size();
    for(;;) {
        check(n>0 && g[0]<=1);
        if(*max_element(g.begin(),g.begin()+n)<=1)return;
        for(int i=0;i+1<n;++i)g[i]=abs(g[i]-g[i+1]);
        --n;
    }
}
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
// A pair of opposite mod-4 signs, not necessarily consecutive.
U break4(U x,U margin) {
    int seen=0;
    for(U p=x|1;p<=x+margin;p+=2) {
        int flag=1<<((p>>1)&1);
        if(!(seen&flag) && isprime(p))seen|=flag;
        if(seen==3)return p-x;
    }
    abort();
}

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

int main() {
    setbuf(stdout,nullptr);
    primecount::set_num_threads(2);
    primesieve::iterator it(2);
    U q=it.next_prime();
    for(U i=1;i<=2000000;++i) {
        check(isprime(i)==(i==q));
        if(i==q)q=it.next_prime();
    }
    vector<int> es{17,21,25,29,33,36,39,41,43,44,45,46,47};
    vector<U> stops;
    for(int e:es)stops.push_back(anchor(e));
    small(stops.front()); stops.push_back(LIMIT);
    for(size_t k=0;k<es.size();++k) {
        int e=es[k], t=e/2+3, r=1<<t;
        U s=U(1)<<e,top=stops[k+1];
        check(top>stops[k]);
        // Montgomery--Vaughan, Thm 2. Span of r gaps in one mod-4 class
        // and of s ordinary gaps, respectively.
        U a=U(r)*(69*t/100), b=s*(34*e/100);
        U stepR=a-a/32,stepS=b-b/8;
        U cntR=(top-3)/stepR+1,cntS=(top-3)/stepS+1;
        U longest[3]{};
        auto worker=[&](int i) {
            U peak=0;
            for(U j=i;j<cntR;j+=3)
                peak=max(peak,break4(3+j*stepR,a-stepR));
            longest[i]=peak;
        };
        thread one(worker,0),two(worker,1);
        worker(2); one.join(); two.join();
        U max4=max({longest[0],longest[1],longest[2]});
        printf("band %d r %d top %llu count4 %llu span4 %llu ",e,r,top,cntR,max4);
        Stats st;
        for(U j=0;j<cntS;++j)break3(3+j*stepS,r,st);
        check(st.span<=b-stepS);
        printf("count3 %llu span3 %llu depth %d\n",cntS,st.span,st.depth);
    }
}
