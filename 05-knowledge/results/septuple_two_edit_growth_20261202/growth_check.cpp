// Exhaustive equal-size transitive substitutions at the d=39 two-edit witness.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

using Mask=std::uint32_t;
using Count=std::uint64_t;
using Board=std::vector<Mask>;
constexpr int q=65537;
constexpr int n=13;
constexpr Mask bound=(1u<<n)-1;
constexpr Mask endpoints=(1u<<5)|(1u<<10)|(1u<<11)|(1u<<12);

void check(bool ok,const char* reason) {
    if(!ok) throw std::runtime_error(reason);
}
bool arc(const Board& board,int x,int y) {
    return (board[x]>>y)&1;
}
bool septuple(Count h) {
    if(h<=7 || h%7) return false;
    Count quotient=h/7-1;
    return (quotient&(quotient-1))==0;
}
Count height(const Board& board) {
    int k=static_cast<int>(board.size());
    Mask size=1u<<k;
    std::vector<Count> ending(k*size);
    for(Mask s=1;s<size;++s) for(Mask a=s;a;a&=a-1) {
        int x=__builtin_ctz(a);
        Mask prev=s^(1u<<x);
        Count ways=(prev==0);
        for(Mask b=prev&~board[x];b;b&=b-1)
            ways+=ending[k*prev+__builtin_ctz(b)];
        ending[k*s+x]=ways;
    }
    return std::accumulate(ending.end()-k,ending.end(),Count(0));
}
bool transitive(const Board& board,Mask subset) {
    Mask degrees=0;
    for(Mask s=subset;s;s&=s-1)
        degrees|=1u<<__builtin_popcount(board[__builtin_ctz(s)]&subset);
    return degrees==((1u<<__builtin_popcount(subset))-1);
}
Board duplicate(const Board& board,Mask subset) {
    std::vector<int> site(board.size());
    std::iota(site.begin(),site.end(),0);
    for(Mask s=subset;s;s&=s-1) site.push_back(__builtin_ctz(s));
    Board out(site.size());
    for(unsigned i=0;i<site.size();++i) for(unsigned j=0;j<site.size();++j) {
        if(site[i]==site[j]?i<j:arc(board,site[i],site[j])) out[i]|=1u<<j;
    }
    return out;
}
// A maximum matching in the crossing graph from out-neighbors to in-neighbors.
int visit_base(const Board& board,int root) {
    Mask all=(1u<<board.size())-1;
    Mask incoming=all^board[root]^(1u<<root);
    std::vector<int> mate(board.size(),-1);
    auto augment=[&](auto& self,int u,Mask& seen)->bool {
        for(Mask probes=board[u]&incoming;probes;probes&=probes-1) {
            int v=__builtin_ctz(probes);
            if(seen&(1u<<v)) continue;
            seen|=1u<<v;
            if(mate[v]==-1 || self(self,mate[v],seen)) {
                mate[v]=u;
                return true;
            }
        }
        return false;
    };
    int r=1;
    for(Mask u=board[root];u;u&=u-1) {
        Mask seen=0;
        r+=augment(augment,__builtin_ctz(u),seen);
    }
    return r;
}

int main() {
    std::array<int,n> points,order;
    int displacement=39;
    for(int& p:points) {
        p=displacement;
        displacement=static_cast<std::int64_t>(displacement)*61090%q;
    }
    std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](int x,int y){return 2*points[x]%q<2*points[y]%q;});
    Board board(n);
    for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
        int diff=(points[j]-points[i]+q)%q;
        if(diff && diff<=q/2) board[i]|=1u<<j;
    }
    check(arc(board,5,10) && arc(board,12,11),"source direction");
    board[5]^=1u<<10; board[10]^=1u<<5;
    board[12]^=1u<<11; board[11]^=1u<<12;
    check(height(board)==458759,"two-edit witness");
    std::array<int,n> bases={5,4,4,4,4,4,4,4,4,4,5,4,6};
    for(int i=0;i<n;++i) check(visit_base(board,i)==bases[i],"existing root visit base");

    std::array<int,8> inserted{};
    int added_hits=0;
    for(int gap=0;gap<n;++gap) for(int lift:{0,1}) {
        Mask beats=0;
        for(int j=0;j<n;++j) {
            int endpoint=order[j];
            int old_lift=2*points[endpoint]>=q;
            if(int(j>=gap)^lift^old_lift) beats|=1u<<endpoint;
        }
        Board expanded=board;
        for(int i=0;i<n;++i) if(!(beats>>i&1)) expanded[i]|=1u<<n;
        expanded.push_back(beats);
        ++inserted.at(visit_base(expanded,n));
        added_hits+=septuple(height(expanded));
    }
    check(inserted==std::array<int,8>{0,0,0,0,15,6,3,2} && !added_hits,"insertion census");
    std::cout<<"Added block bases: 4 x 15, 5 x 6, 6 x 3, 7 x 2; one-copy targets: 0\n";

    int ordered=0,cyclic=0,multiples=0,hits=0;
    Count lo=std::numeric_limits<Count>::max(),hi=0;
    std::array<int,10> ordered_size{},cyclic_size{};
    for(Mask s=1;s<=bound;++s) {
        if(s&endpoints) continue;
        int count=__builtin_popcount(s);
        if(!transitive(board,s)) {
            ++cyclic;
            ++cyclic_size[count];
            continue;
        }
        ++ordered;
        ++ordered_size[count];
        Count h=height(duplicate(board,s));
        multiples+=h%7==0;
        hits+=septuple(h);
        lo=std::min(lo,h);
        hi=std::max(hi,h);
    }
    check(ordered==294 && cyclic==217 && multiples==45 && !hits,"equal doubling census");
    check(lo==1612527 && hi==87024767843ULL,"range");
    std::cout<<"Growing sites | transitive | cyclic\n";
    for(int k=1;k<=9;++k) std::cout<<k<<" "<<ordered_size[k]<<" "<<cyclic_size[k]<<"\n";
    std::cout<<"294 ordered, 217 cyclic; doubled heights "<<lo<<".."<<hi
             <<"; multiples of seven "<<multiples<<"; target hits "<<hits<<"\n";
}
