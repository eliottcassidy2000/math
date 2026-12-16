// GF(2) Hankel rank by a stopped polynomial Euclidean algorithm.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cstdlib>
using Bits = std::vector<uint64_t>;

static int degree(const Bits& a, int top) {
    for(int i=top/64; i>=0; --i)
        if(a[i]) return 64*i+63-__builtin_clzll(a[i]);
    return -1;
}

static void reduceTerm(uint64_t* __restrict a, const uint64_t* __restrict b,
                       int d, int shift) {
    a += shift/64;
    int k=shift%64, n=d/64+1;
    if(k==0) {
        for(int j=0;j<n;++j) a[j]^=b[j];
    } else {
        a[0] ^= b[0]<<k;
        for(int j=1;j<n;++j) a[j]^=(b[j]<<k)|(b[j-1]>>(64-k));
        a[n] ^= b[n-1]>>(64-k);
    }
}

struct Result { int rank, upper, lower; };
static Result hankel(const unsigned char* s, int n, int m) {
    if(m>n) std::swap(n,m);
    int L=n+m-1;
    Bits a(L/64+2), b(L/64+2);
    a[L/64]=uint64_t(1)<<(L%64);
    for(int i=0;i<L;++i) b[i/64]|=uint64_t(s[i])<<(i%64);
    int D=L, d=degree(b,L);
    while(d>=m-1) {
        if(d==m-1) return {m,d,d};
        do {
            reduceTerm(a.data(),b.data(),d,D-d);
            D=degree(a,D);
        } while(D>=d);
        std::swap(a,b);
        std::swap(D,d);
    }
    int nullity=std::max(0,std::min(m-(L-D),m-1-d));
    return {m-nullity,D,d};
}


// Independent elimination, only for short strings.
static int direct(const unsigned char* s, int n, int m) {
    unsigned pivots[16]={};
    int rank=0;
    for(int i=0;i<n;++i) {
        unsigned x=0;
        for(int j=0;j<m;++j) x=(x<<1)|s[i+j];
        while(x) {
            int j=31-__builtin_clz(x);
            if(!pivots[j]) { pivots[j]=x; ++rank; break; }
            x ^= pivots[j];
        }
    }
    return rank;
}

static void control() {
    unsigned char bits[16];
    int tests=0;
    for(int L=1;L<=14;++L)
        for(int z=0;z<(1<<L);++z) {
            for(int j=0;j<L;++j) bits[j]=(z>>j)&1;
            for(int m=1;m<=L;++m) {
                int n=L+1-m;
                if(direct(bits,n,m)!=hankel(bits,n,m).rank) std::abort();
                ++tests;
            }
        }
    std::printf("control %d rectangles\n",tests);
}

int main(int argc, char**argv) {
    control();
    if(argc<2 || argc>3) return 2;
    int limit=argc==3 ? std::atoi(argv[2]) : 22;
    if(limit<1 || limit>23) return 2;
    std::vector<unsigned char> c(1<<(limit+1));
    FILE* f=std::fopen(argv[1],"rb");
    if(!f || std::fread(c.data(),1,c.size(),f)!=c.size()) return 3;
    std::fclose(f);
    if(*std::max_element(c.begin(),c.end())>1) return 4;
    for(int i=1;i<=limit;i++) {
        int h=1<<i;
        std::vector<unsigned char> s(h);
        for(int j=0;j<h;++j) s[j]=c[j]^c[h+j];
        for(int start=0;start<2;start++) {
            auto z=hankel(s.data()+start,h/2,h/2);
            std::printf("%d %d %d %d %d %d\n",i,start,h/2,z.rank,z.upper,z.lower);
            std::fflush(stdout);
        }
    }
}
