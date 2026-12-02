// Short cut certificates within the specified 13-return modular clock.
#include <algorithm>
#include <array>
#include <vector>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>

constexpr int q = 65537, count = q/2;
template<int n> struct Clock {
static constexpr int cuts=1<<(n-1);
using Table = std::array<unsigned char,cuts>;

struct Shape {
    std::array<int,n> order;
    int marked = 0;
    explicit Shape(int d) {
        std::array<int,n> p;
        for (int& v:p) { v=d; d=std::int64_t(d)*61090 % q; }
        std::iota(order.begin(),order.end(),0);
        std::sort(order.begin(),order.end(),[&](int i,int j){return 2*p[i]%q<2*p[j]%q;});
        for (int j=0;j<n;++j) {
            int bit=(2*p[order[j]]>=q) ^ (2*p[order[(j+1)%n]]>=q) ^ (j==n-1);
            marked|=bit<<j;
        }
    }
    int entropy(int sites) const {
        int next=(sites>>1)|((sites&1)<<(n-1));
        int u=(sites&next&marked)!=0, v=(~sites&~next&marked)!=0;
        return __builtin_popcount(unsigned(sites^next))-1+u+v+u*v;
    }
    Table table() const {
        std::array<int,n> location;
        for (int i=0;i<n;++i) location[order[i]]=i;
        Table e{};
        int sites=0;
        for (int i=1;i<cuts;++i) {
            sites^=1<<location[__builtin_ctz(unsigned(i))];
            e[i^(i>>1)]=entropy(sites);
        }
        return e;
    }
    int bracelet() const {
        int best=1<<n;
        for (int shift=0;shift<n;++shift) for (int step:{1,-1}) {
            int w=0;
            for (int i=0;i<n;++i) w|=((marked>>((shift+step*i+n)%n))&1)<<i;
            best=std::min(best,w);
        }
        return best;
    }
};

static void test(int phase, int first, int second) {
    Table own=Shape(phase).table();
    int type=Shape(phase).bracelet();
    std::array<int,cuts> wrong{}, impossible{}, feasible_other{};
    std::vector<int> both;
    int same=0;
    for (int d=1;d<=count;++d) {
        Shape s(d);
        auto e=s.table();
        if (e[first]==own[first] && e[second]==own[second]) both.push_back(d);
        if (e==own) { ++same; continue; }
        bool same_type=s.bracelet()==type;
        for (int mask=1;mask<cuts;++mask) if (e[mask]==own[mask]) {
            ++wrong[mask];
            if (same_type) ++feasible_other[mask]; else ++impossible[mask];
        }
    }
    int min_wrong=*std::min_element(wrong.begin()+1,wrong.end());
    int min_impossible=*std::min_element(impossible.begin()+1,impossible.end());
    if (same!=1 || both!=std::vector<int>{phase} || !min_impossible)
        throw std::runtime_error("two-cut certificate");
    std::cout<<"n="<<n<<" phase "<<phase<<": unique cut pair "
             <<first<<"="<<int(own[first])<<", "<<second<<"="<<int(own[second])
             <<"; best single reading retains "<<min_wrong<<" other phases. Every cut retains "
             <<min_impossible<<" or more phases of different shape.\n";
    int best=int(std::min_element(feasible_other.begin()+1,feasible_other.end())-feasible_other.begin());
    std::cout<<"Under its own shape promise: cut "<<best<<"="<<int(own[best])
             <<" retains "<<feasible_other[best]<<" other phases.\n";
}

static void find_pair(int phase) {
    Table own=Shape(phase).table();
    std::array<int,cuts> alternatives{};
    for (int d=1;d<=count;++d) if (d!=phase) {
        auto e=Shape(d).table();
        for (int mask=1;mask<cuts;++mask) alternatives[mask]+=e[mask]==own[mask];
    }
    int first=std::min_element(alternatives.begin()+1,alternatives.end())-alternatives.begin();
    std::array<int,cuts> remaining{};
    for (int d=1;d<=count;++d) if (d!=phase) {
        auto e=Shape(d).table();
        if (e[first]!=own[first]) continue;
        for (int mask=1;mask<cuts;++mask) remaining[mask]+=e[mask]==own[mask];
    }
    int second=std::min_element(remaining.begin()+1,remaining.end())-remaining.begin();
    test(phase,first,second);
}
};
int main() {
    Clock<13>::test(39,106,2106);
    Clock<12>::find_pair(58);
}
