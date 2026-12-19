// Joint prefix recurrence of c[t], c[t] & c[t+1] over F_2.
// Input: 2^k bytes in {0,1}, k >= 6. Use the prefix if the file is longer.
// Build without -DNDEBUG. See RULE30-NIM-JOINT-BASIS.md.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#if defined(__aarch64__) && defined(__ARM_FEATURE_AES)
#include <arm_neon.h>
#elif defined(__PCLMUL__)
#include <immintrin.h>
#endif
using W = uint64_t;
using Poly = std::vector<W>;
using Big = __uint128_t;
using Mat = std::array<std::array<Poly,3>,3>;
using Res = std::array<std::array<Poly,2>,3>;

static inline void addprod(W* out,W a,W b){
#if defined(__aarch64__) && defined(__ARM_FEATURE_AES)
    vst1q_u64(out,veorq_u64(vld1q_u64(out),vreinterpretq_u64_p128(vmull_p64(a,b))));
#elif defined(__PCLMUL__)
    auto p=_mm_clmulepi64_si128(_mm_set_epi64x(0,a),_mm_set_epi64x(0,b),0);
    auto addr=reinterpret_cast<__m128i*>(out);
    _mm_storeu_si128(addr,_mm_xor_si128(_mm_loadu_si128(addr),p));
#else
    Big p=0;
    while(b){ p ^= Big(a)<<__builtin_ctzll(b); b &= b-1; }
    out[0]^=W(p); out[1]^=W(p>>64);
#endif
}

// out = a*b (n words per argument, 2n output, 4n scratch).
static void mul(W* out,const W* a,const W* b,int n,W* tmp){
    if(n<=8){
        std::fill(out,out+2*n,0);
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) addprod(out+i+j,a[i],b[j]);
        return;
    }
    int h=n/2;
    mul(out,a,b,h,tmp);
    mul(out+n,a+h,b+h,h,tmp);
    for(int i=0;i<h;++i){
        tmp[i]=a[i]^a[i+h];
        tmp[h+i]=b[i]^b[i+h];
    }
    mul(tmp+n,tmp,tmp+h,h,tmp+2*n);
    for(int i=0;i<n;++i) tmp[n+i]^=out[i]^out[n+i];
    for(int i=0;i<n;++i) out[h+i]^=tmp[n+i];
}

struct Basis {
    int degree[3]={0,1,1};
    int unit[3]={1,0,0};
    int maxdev=0, first=0, last=0, length;
    bool report;
    bool less(int i,int j) const{
        return degree[i]<degree[j] || (degree[i]==degree[j] && i<j);
    }
    void record(int t){
        int j=t+1;
        for(int i=0;i<3;++i) if(unit[i]) j=std::min(j,degree[i]);
        assert(j<=t);
        if(abs(3*j-2*t)>maxdev){maxdev=abs(3*j-2*t); first=t;}
        if(report && !(t&(t-1))){
            std::printf("m=%d J=%d max_abs(3J-2m)=%d first=%d\n",t,j,maxdev,first);
            std::fflush(stdout);
        }
        last=j;
    }
    Mat leaf(const Res& in,int offset){
        W r[3][2];
        Big p[3][3]={};
        for(int i=0;i<3;++i){
            p[i][i]=1;
            for(int j=0;j<2;++j) r[i][j]=in[i][j][0];
        }
        for(int k=0;k<64;++k) for(int col=0;col<2;++col){
            if(col && offset+k+1==length) break;
            int pivot=-1;
            for(int i=0;i<3;++i) if((r[i][col]>>k)&1)
                if(pivot<0 || less(i,pivot)) pivot=i;
            assert(pivot!=-1);
            for(int i=0;i<3;++i) if(i!=pivot && ((r[i][col]>>k)&1)){
                for(int j=0;j<2;++j) r[i][j]^=r[pivot][j];
                for(int j=0;j<3;++j) p[i][j]^=p[pivot][j];
                unit[i]^=unit[pivot];
            }
            for(int j=0;j<2;++j) r[pivot][j]<<=1;
            for(int j=0;j<3;++j) p[pivot][j]<<=1;
            unit[pivot]=0;
            ++degree[pivot];
            if(!col) record(offset+k+1);
        }
        Mat out;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j){
            assert((p[i][j]>>64)<=1);
            out[i][j]={W(p[i][j]),W(p[i][j]>>64)};
        }
        return out;
    }
    Mat build(const Res& in,int n,int offset){
        if(n==1) return leaf(in,offset);
        const int h=n/2;
        Mat a=build(in,h,offset);
        Res next;
        Poly temp(6*h);
        W* v=temp.data();
        for(int i=0;i<3;++i) for(int j=0;j<2;++j){
            Poly& c=next[i][j]; c.resize(h);
            for(int k=0;k<3;++k){
                const W* x=a[i][k].data();
                const W* y=in[k][j].data();
                // Middle h words of x*y, including x's degree-64h bit.
                mul(v,x,y,h,v+2*h);
                for(int s=0;s<h;++s) c[s]^=v[s+h]^(y[s]&-x[h]);
                mul(v,x,y+h,h,v+2*h);
                for(int s=0;s<h;++s) c[s]^=v[s];
            }
        }
        Mat b=build(next,h,offset+64*h), out;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j){
            Poly& c=out[i][j]; c.resize(n+1);
            for(int k=0;k<3;++k){
                const W* x=b[i][k].data();
                const W* y=a[k][j].data();
                mul(v,x,y,h,v+2*h);
                for(int s=0;s<n;++s) c[s]^=v[s];
                for(int s=0;s<h;++s) c[h+s]^=(y[s]&-x[h])^(x[s]&-y[h]);
                c[n]^=x[h]&y[h];
            }
        }
        return out;
    }
    int run(const std::vector<unsigned char>& bits,bool verbose){
        length=int(bits.size()); report=verbose;
        int n=length/64;
        Res in;
        for(auto& row:in) for(auto& c:row) c.resize(n);
        for(int t=0;t<length;++t){
            assert(bits[t]<=1);
            if(bits[t]){
                in[0][0][t/64]|=W(1)<<(t%64);
                if(t+1<length && bits[t+1]) in[0][1][t/64]|=W(1)<<(t%64);
            }
        }
        in[1][0][0]=in[2][1][0]=1;
        Mat a=build(in,n,0);
        // Check every final approximant, shifted leading position and unit.
        Poly tmp(6*n);
        for(int i=0;i<3;++i){
            assert(int(a[i][0][0]&1)==unit[i]);
            int best=-1,lead=-1;
            for(int j=0;j<3;++j){
                const Poly& c=a[i][j];
                int w=n;
                while(w>=0 && !c[w]) --w;
                if(w<0) continue;
                int d=w*64+63-__builtin_clzll(c[w])+(j!=0);
                if(d>=best){ best=d; lead=j; }
            }
            assert(best==degree[i] && lead==i);
            for(int j=0;j<2;++j){
                mul(tmp.data(),a[i][0].data(),in[0][j].data(),n,tmp.data()+2*n);
                for(int s=0;s<n;++s){
                    W diff=tmp[s]^a[i][j+1][s];
                    if(s==n-1 && j) diff<<=1;
                    assert(!diff);
                }
            }
            if(report) std::printf("row=%d degree=%d unit=%d\n",i,degree[i],unit[i]);
        }
        assert(degree[0]+degree[1]+degree[2]==2*length+1);
        return last;
    }
};

int main(int argc,char** argv){
    if(argc!=3){std::fprintf(stderr,"usage: %s file log2_length\n",argv[0]);return 1;}
    int k=std::atoi(argv[2]); assert(k>=6 && k<=27);
    std::vector<unsigned char> bits(1<<k);
    auto f=std::fopen(argv[1],"rb");
    if(!f || std::fread(bits.data(),1,bits.size(),f)!=bits.size()) return 2;
    std::fclose(f);
    Basis().run(bits,true);
}
