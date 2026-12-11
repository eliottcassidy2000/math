// Signed counts of the three projected minors in a rational parent's lift.
// c++ -O3 -std=c++17 rational_dominance.cpp -o /tmp/rational-dominance
// /tmp/rational-dominance FIRST_WIDTH LAST_WIDTH [ODD_INVERSE_SLOPE OFFSET]
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint32_t;
using Tally = std::int64_t;
using Counts = std::array<Tally,8>;

unsigned minors(unsigned d, unsigned e) {
    auto determinant = [&](int a, int b) {
        return (((d >> a) & (e >> b)) ^ ((d >> b) & (e >> a))) & 1u;
    };
    return determinant(0,1) | (determinant(1,2) << 1) | (determinant(0,2) << 2);
}

Tally direct_count(const std::vector<Word>& f) {
    Word size=f.size();
    std::vector<int> bins(size);
    Tally total=0;
    for (Word d=0; d<size; ++d) {
        std::fill(bins.begin(),bins.end(),0);
        for (Word x=0; x<size; ++x) ++bins[f[x]^f[x^d]];
        for (auto count:bins) total+=Tally(count)*count;
    }
    return total;
}

void census(int h, Word inverse_slope, Word offset) {
    Word n = 1u << (h-1), modulus = 2*n;
    std::vector<Word> native{0};
    for (Word size=1; size<modulus; size*=2) {
        std::vector<Word> next(2*size);
        for (Word x=0; x<size; ++x) {
            next[2*x]=2*native[x];
            next[2*x+1]=1+2*native[(3*x+2)&(size-1)];
        }
        native.swap(next);
    }
    std::vector<Word> f(n), proj(n);
    for (Word x=0; x<modulus; ++x) {
        Word w=(inverse_slope*x+offset)&(modulus-1);
        if (w<n) f[w]=native[x];
    }
    for (Word x=0; x<n; ++x)
        proj[x]=((x>>(h-3))&3)|((x&1)<<2);

    // For raw direction d group the two endpoints of each undirected edge.
    // Only the lower output difference is relevant to the collision bin.
    // Keep all eight projected-minor labels as indices; at most four occur.
    struct Bucket {
        std::array<std::array<int,8>,2> signed_counts{};
        int edges=0;
    };
    std::vector<Bucket> bins(n);
    std::vector<Word> used;
    std::array<Counts,2> signed_planes{};
    for (auto& counts:signed_planes) counts[0]=Tally(n)*n; // d=0
    Tally lower=Tally(n)*n;
    for (Word d=1; d<n; ++d) {
        Word pd=proj[d], bit=d & -d;
        std::array<unsigned,8> key{};
        for (Word i=0; i<8; ++i) key[i]=minors(pd,i);
        for (Word base=0; base<n; base+=2*bit) {
            for (Word x=base; x<base+bit; ++x) {
                Word diff=f[x]^f[x^d];
                Word out=diff&(n-1);
                auto& b=bins[out];
                if (!b.edges) used.push_back(out);
                ++b.edges;
                auto px=proj[x], label=key[px];
                int sign=diff&n ? -1 : 1;
                b.signed_counts[0][label]+=sign;
                bool cubic_flip=(px==7) != ((px^pd)==7);
                b.signed_counts[1][label]+=cubic_flip ? -sign : sign;
            }
        }
        for (Word out:used) {
            auto& b=bins[out];
            lower+=4*Tally(b.edges)*b.edges;
            for (unsigned cubic=0; cubic<2; ++cubic) {
                const auto& signs=b.signed_counts[cubic];
                for (unsigned i=0; i<8; ++i) {
                    int ci=signs[i];
                    if (!ci) continue;
                    signed_planes[cubic][0]+=4*Tally(ci)*ci;
                    for (unsigned j=i+1; j<8; ++j)
                        signed_planes[cubic][i^j]+=8*Tally(ci)*signs[j];
                }
            }
            b=Bucket{};
        }
        used.clear();
    }
    std::cout<<"h="<<h<<" lower="<<lower<<" signed=";
    for (auto z:signed_planes[0]) std::cout<<' '<<z;
    std::cout<<" cubic_signed=";
    for (auto z:signed_planes[1]) std::cout<<' '<<z;
    std::cout<<" counts=";
    for (unsigned form=0; form<16; ++form) {
        Tally score=lower;
        for (unsigned s=0; s<8; ++s)
            score+=(__builtin_parity(s&form) ? -1 : 1)*signed_planes[form>>3][s];
        if (h<=8) {
            // Direct independent check, including the actual arithmetic lifts.
            std::vector<Word> alt(modulus), arithmetic(modulus);
            Word m=n/4;
            for (Word x=0; x<modulus; ++x) {
                Word raw=(inverse_slope*x+offset)&(modulus-1);
                unsigned p=proj[raw&(n-1)];
                unsigned u=p&1, v=(p>>1)&1, w=p>>2;
                unsigned terms=(u&v)|((v&w)<<1)|((u&w)<<2)|((u&v&w)<<3);
                alt[raw^(n*__builtin_parity(terms&form))]=native[x];
                unsigned alpha=form&1, beta=(form>>1)&1;
                arithmetic[((1+2*m*beta)*raw+m*alpha)&(modulus-1)]=native[x];
            }
            if (direct_count(alt)!=4*score ||
                ((form==0 || form==1 || form==2 || form==7) &&
                 direct_count(arithmetic)!=4*score))
                throw std::runtime_error("direct lift counts disagree");
        }
        std::cout<<' '<<4*score;
    }
    std::cout<<std::endl;
}

int main(int argc,char** argv) {
    if (argc!=3 && argc!=5) return 2;
    int first=std::stoi(argv[1]), last=std::stoi(argv[2]);
    Word slope=argc==5 ? std::stoul(argv[3]) : 9;
    Word offset=argc==5 ? std::stoll(argv[4]) : 2;
    if (first<5 || last<first || last>20 || !(slope&1)) return 2;
    for (int h=first;h<=last;++h) census(h,slope,offset);
}
