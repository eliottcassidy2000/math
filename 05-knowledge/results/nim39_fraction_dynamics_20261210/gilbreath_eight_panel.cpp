// All alignments of the differenced mod-four prime signs.
// c++ -O3 -std=c++17 gilbreath_eight_panel.cpp -o /tmp/p8 && /tmp/p8 16384 32
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using U = std::uint64_t;
using Bits = std::vector<U>;

int main(int argc,char** argv) {
    int B = argc>1 ? std::stoi(argv[1]) : 1024;
    int extra = argc>2 ? std::stoi(argv[2]) : 32;
    if (B<8 || B>16384 || B&(B-1) || extra<1 || extra>256)
        throw std::invalid_argument("width or slack");
    int R=B+extra, count=(R+2)*B-1, W=(R+2+63)/64;
    std::vector<Bits> blocks(B,Bits(W));
    // Segmented odd sieve as in gilbreath_turn_rank.cpp, with p[0]=3.
    const U limit=100000, span=1<<17;
    std::vector<char> small(limit+1,1), keep(span);
    std::vector<U> factors;
    for(U d=3;d<=limit;d+=2) if(small[d]){
        factors.push_back(d);
        for(U x=d*d;x<=limit;x+=2*d)small[x]=0;
    }
    U last=0;
    int i=0;
    for(U l=3;i<count && l+2*span<=limit*limit;l+=2*span){
        std::fill(keep.begin(),keep.end(),1);
        for(U d:factors){
            if(d*d>=l+2*span)break;
            U p=std::max(d*d, ((l+d-1)/d)*d);
            if(!(p&1))p+=d;
            for(U t=(p-l)/2;t<span;t+=d)keep[t]=0;
        }
        for(U t=0;t<span && i<count;++t) if(keep[t]){
            last=l+2*t;
            int r=i/B;
            if((last&3)==3)blocks[i%B][r/64]|=U(1)<<(r%64);
            ++i;
        }
    }
    if(i!=count)throw std::runtime_error("sieve exhausted");
    std::cout<<"B "<<B<<" rows "<<R<<" last index "<<i-1<<" prime "<<last<<std::endl;
    // Column j has entries f[j+rB] xor f[j+(r+1)B].
    std::vector<int> stamp(R,-1), histogram(B+1);
    std::vector<Bits> basis(R,Bits(W));
    for(int j=0;j<2*B-1;++j){
        Bits v(W);
        const Bits& col=blocks[j%B];
        for(int t=0;t<W;++t){
            U a=col[t], b=t+1<W ? col[t+1] : 0;
            U x=a^((a>>1)|(b<<63));
            v[t]=j<B ? x : ((x>>1)|(((b^(b>>1))&1)<<63));
        }
        int birth=j;
        for(int t=0;t<W;++t){
            while(v[t]){
                int l=64*t+__builtin_ctzll(v[t]);
                if(l>=R)break;
                if(stamp[l]<0){
                    basis[l].swap(v);
                    stamp[l]=birth;
                    break;
                }
                if(stamp[l]<birth){
                    basis[l].swap(v);
                    std::swap(stamp[l],birth);
                }
                for(int a=t;a<W;++a)v[a]^=basis[l][a];
            }
        }
        // Recount from the basis to avoid any bookkeeping on displaced stamps.
        if(j>=B-1){
            int rank=0;
            for(int time:stamp)rank+=(time>j-B);
            ++histogram[rank];
        }
    }
    for(int r=0;r<=B;++r)if(histogram[r])
        std::cout<<"rank "<<r<<" phases "<<histogram[r]<<'\n';
    return histogram[B]==B?0:1;
}
