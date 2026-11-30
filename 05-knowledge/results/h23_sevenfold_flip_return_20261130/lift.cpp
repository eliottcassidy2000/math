// C++17. Enumerate marked extensions by the odd-cycle cut and replay path counts.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Rows = std::vector<int>;
constexpr int left_goal = 735, right_goal = 763;
const Rows base{78,60,56,48,33,65,30};

void require(bool ok, const char* msg) { if (!ok) throw std::runtime_error(msg); }
int low(int x) { return __builtin_ctz(unsigned(x)); }
int full(const Rows& r) { return (1 << r.size()) - 1; }

Rows flip(Rows r, int a, int b) { r[a] ^= 1<<b; r[b] ^= 1<<a; return r; }
Rows append(Rows r, int wins) {
    int n = int(r.size());
    for (int i=0; i<n; ++i) if (!(wins & (1<<i))) r[i] |= 1<<n;
    r.push_back(wins);
    return r;
}

// In --catalog most entries are discarded. Stop as soon as an upper cap is met.
int height(const Rows& r, int cap=100000000) {
    int count = 0;
    auto visit = [&](auto&& self, int u, int remaining) -> void {
        if (count >= cap) return;
        if (!remaining) { ++count; return; }
        for (int k=r[u]&remaining; k; k&=k-1) {
            int v=low(k); self(self,v,remaining^(1<<v));
        }
    };
    for (int i=0; i<int(r.size()); ++i) visit(visit,i,full(r)^(1<<i));
    return count;
}

bool strong(const Rows& r) {
    for (int i=0; i<int(r.size()); ++i) {
        int seen=1<<i, old;
        do {
            old=seen;
            for (int k=old; k; k&=k-1) seen |= r[low(k)];
        } while (seen!=old);
        if (seen!=full(r)) return false;
    }
    return true;
}

// Visit directed paths of all sizes and with all starting points exactly once.
template<class Function> void each_path(const Rows& r, Function use) {
    auto visit = [&](auto&& self, int first, int last, int mask) -> void {
        use(first,last,mask);
        for (int k=r[last]&~mask; k; k&=k-1) {
            int next=low(k); self(self,first,next,mask|(1<<next));
        }
    };
    for (int i=0; i<int(r.size()); ++i) visit(visit,i,i,1<<i);
}

std::vector<int> subset_heights(const Rows& r) {
    std::vector<int> h(full(r)+1);
    h[0]=1;
    each_path(r,[&](int,int,int mask){ ++h[mask]; });
    return h;
}

std::vector<int> extensions(const Rows& r) {
    int n=int(r.size()), all=full(r);
    auto h=subset_heights(r);
    std::vector<std::vector<int>> w(n,std::vector<int>(n));
    each_path(r,[&](int first,int last,int mask) {
        if (!__builtin_parity(unsigned(mask))) w[first][last] += h[all^mask];
    });
    std::vector<int> child(all+1,h[all]);
    for (int m=1; m<=all; ++m) {
        int b=low(m), rest=m^(1<<b), change=0;
        for (int i=0; i<n; ++i) if (i!=b)
            change += (rest & (1<<i)) ? -w[i][b] : w[b][i];
        child[m]=child[rest]+2*change;
    }
    return child;
}

struct Census {
    std::array<long long,16> nodes{}, hits{};
    long long total_hits() const { return std::accumulate(hits.begin(),hits.end(),0LL); }
};

void grow(const Rows& left,const Rows& right,Census& c) {
    int n=int(left.size());
    require(n<15,"growth did not terminate before array limit");
    ++c.nodes[n];
    auto h=extensions(left), g=extensions(right);
    // Children with a uniform row against the current board are not mixed.
    for (int m=1; m<full(left); ++m) if (h[m]<=left_goal && g[m]<=right_goal) {
        if (h[m]==left_goal && g[m]==right_goal) ++c.hits[n+1];
        grow(append(left,m),append(right,m),c);
    }
}

Census tree(const Rows& left,const Rows& right) {
    // A homogeneous pair forcing strong enlargement would already induce this
    // ear on the original right-hand core. R -> low -> high -> R.
    require(strong(right),"right root must be strong");
    int n=int(right.size());
    Rows ear=append(append(right,0),full(right));
    require(height(ear,right_goal+1)>right_goal,"two-vertex ear is viable");
    require(int(ear.size())==n+2,"ear size");
    Census c;
    grow(left,right,c);
    return c;
}

using Pair=std::pair<int,int>;
std::vector<Pair> free_pairs() {
    std::vector<Pair> pairs;
    for (int i=0;i<7;++i) for (int j=i+1;j<7;++j)
        if (Pair{i,j}!=Pair{2,6}) pairs.emplace_back(i,j);
    return pairs;
}

// Four arcs on the returning portion of each marked pentagon; the fifth is the flip.
std::vector<int> pentagon_requirements(const std::vector<Pair>& pairs) {
    std::vector<int> masks;
    for (auto endpoints : {Pair{2,6},Pair{6,2}}) {
        auto [first,last]=endpoints;
        for (int a : {0,1,3,4,5}) for (int b : {0,1,3,4,5}) for (int c : {0,1,3,4,5}) {
            if (a==b||b==c||a==c) continue;
            std::array<int,5> path{first,a,b,c,last};
            int mask=0; bool ok=true;
            for (int j=0;j<4;++j) {
                int u=path[j], v=path[j+1];
                if (!(base[u]&(1<<v))) {ok=false;break;}
                auto p=Pair{std::min(u,v),std::max(u,v)};
                mask |= 1<<std::distance(pairs.begin(),std::find(pairs.begin(),pairs.end(),p));
            }
            if (ok) masks.push_back(mask);
        }
    }
    require(masks.size()==10,"marked five-cycles");
    return masks;
}

std::array<int,12> marked_weights(const Rows& r) {
    int tail=(r[6]&(1<<2)) ? 6 : 2, head=8-tail;
    auto h=subset_heights(r);
    std::array<int,12> weights{};
    each_path(r,[&](int first,int last,int mask) {
        int length=__builtin_popcount(unsigned(mask));
        if (first==head && last==tail && length>=3 && length%2)
            weights[length]+=h[full(r)^mask];
    });
    return weights;
}

void check_contributions(const Rows& r, std::array<int,5> expected) {
    auto a=marked_weights(r), b=marked_weights(flip(r,2,6));
    for (int j=0;j<5;++j)
        require(b[2*j+3]-a[2*j+3]==expected[j],"marked complement weights");
}

void witnesses() {
    Rows left=flip(flip(base,0,3),1,6);
    auto stages = [&](const Rows& r,int h,int g){
        require(height(r)==h && height(flip(r,2,6))==g,"literal path count");
    };
    stages(base,105,109);
    check_contributions(base,{0,2,0,0,0});
    stages(left,101,81);
    left=append(left,29); stages(left,351,365);
    left=append(left,32); stages(left,735,763);
    check_contributions(left,{6,-1,7,2,0});
    require(left==Rows{326,508,312,305,289,193,412,285,32},"nine-vertex rows");
    auto pairs=free_pairs();
    auto requirements=pentagon_requirements(pairs);
    int damage=0;
    for (int j=0;j<int(pairs.size());++j) {
        auto [a,b]=pairs[j];
        if ((left[a]^base[a])&(1<<b)) damage|=1<<j;
    }
    require(std::count_if(requirements.begin(),requirements.end(),
                         [&](int m){return !(m&damage);})==8,"pentagons retained");
    left=flip(base,0,4);
    for (int m : {32,253,255,255}) left=append(left,m);
    stages(left,735,763);
    check_contributions(left,{0,-7,10,10,1});
    auto all=extensions(base);
    for (int m=0;m<=127;++m) require(all[m]==height(append(base,m)),"independent extension");
}

void repairs() {
    auto pairs=free_pairs();
    auto requirements=pentagon_requirements(pairs);
    int candidates=0, perfect=0;
    for (int mask=0; mask<(1<<pairs.size()); ++mask) {
        int kept=int(std::count_if(requirements.begin(),requirements.end(),
                             [&](int req){return !(mask&req);}));
        bool one=__builtin_popcount(unsigned(mask))==1;
        if (kept<9 && !one) continue;
        Rows left=base;
        for (int j=0;j<int(pairs.size());++j) if (mask&(1<<j))
            left=flip(left,pairs[j].first,pairs[j].second);
        auto c=tree(left,flip(left,2,6));
        if (kept>=9) { ++candidates; perfect+=(kept==10); require(!c.total_hits(),"nine survive"); }
        if (one && pairs[low(mask)]==Pair{0,4})
            require(c.hits[11]==24 && c.total_hits()==24,"single repair success");
        else if (one) require(!c.total_hits(),"unexpected successful single repair");
        if (!mask) require(c.nodes[7]==1 && c.nodes[8]==126 && c.nodes[9]==394 &&
                           c.nodes[10]==43 && c.nodes[11]==0,"original extension tree");
    }
    require(candidates==64 && perfect==8,"nine- and ten-pentagon candidate counts");
    std::cout<<"Exactly eight of the ten original pentagons can survive. "
               "All 20 one-edge repairs checked.\n";
}

void catalogue() {
    std::array<int,10> population{}, roots{}, h763{}, target_edges{};
    std::string word;
    while (std::cin >> word) {
        int n=1;
        while (n*(n-1)/2<int(word.size())) ++n;
        require(n>=3 && n<=9 && n*(n-1)/2==int(word.size()),"plain gentourng output expected");
        Rows r(n);
        int pos=0;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
            char ch=word[pos++];
            require(ch=='1'||ch=='0',"not an orientation");
            if (ch=='1') r[i]|=1<<j; else r[j]|=1<<i;
        }
        ++population[n];
        int h=height(r,764);
        if (h!=109 && h!=763) continue;
        if (h==763) ++h763[n];
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
            Rows other=flip(r,i,j);
            if (h==109 && height(other,106)==105) {
                ++roots[n]; require(!tree(other,r).total_hits(),"induced marked lift");
            }
            if (h==763 && height(other,736)==735) ++target_edges[n];
        }
    }
    require(population==std::array<int,10>{0,0,0,1,1,6,35,353,6008,178133},
            "supply the full strong catalogue at orders 3 through 9");
    require(roots==std::array<int,10>{0,0,0,0,0,0,0,4,4,2},"marked reduced roots");
    require(h763==std::array<int,10>{0,0,0,0,0,0,0,0,0,113},"763 catalogue");
    require(target_edges==std::array<int,10>{0,0,0,0,0,0,0,0,0,14},"marked nine-vertex targets");
    std::cout<<"Ten reduced 105-to-109 marked roots checked. "
               "Fourteen target marks on the order-nine representatives.\n";
}

int main(int argc,char** argv) {
    witnesses();
    std::cout<<"Both explicit 735-to-763 flips independently verified.\n";
    if (argc==1) return 0;
    require(argc==2,"expected --repairs or --catalog");
    std::string mode=argv[1];
    if (mode=="--repairs") repairs();
    else if (mode=="--catalog") catalogue();
    else throw std::runtime_error("unknown option");
}
