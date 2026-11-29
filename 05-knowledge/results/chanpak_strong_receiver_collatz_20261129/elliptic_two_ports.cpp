// Quotient path-cover and Hamilton-cycle polynomials with expandable digits 0,1.
// Compile with c++ -std=c++17 -O3 elliptic_two_ports.cpp -o /tmp/elliptic-two
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Count = std::uint64_t;
constexpr int subsets = 1 << 9;
constexpr int side = 16; // <= 9 outside vertices + 6 colors per coordinate
using Poly = std::array<std::array<Count, side>, side>;
struct Term {int a,b; Count c;};
using Sparse = std::vector<Term>;
using Table = std::array<Poly, subsets>;
constexpr int none = 11;
bool edge(int i, int j) {
    if (i == none || j == none) return true;
    const int delta = (j-i+11)%11;
    return delta==1 || delta==3 || delta==4 || delta==5 || delta==9;
}

struct Gap {int first,last,a,b;};
constexpr std::array<Gap,4> gaps{{{none,none,0,0},{0,0,1,0},{1,1,0,1},{0,1,1,1}}};
void extend(Poly &dest,const Sparse& prefix, int old, int next) {
    for (auto g : gaps) {
        if (g.first==none ? !edge(old,next) : !edge(old,g.first) || !edge(g.last,next)) continue;
        for (auto x:prefix) dest[x.a+g.a][x.b+g.b] += x.c;
    }
}
Sparse terms(const Poly& v) {
    Sparse s;
    for(int i=0;i<side;++i) for(int j=0;j<side;++j)
        if(v[i][j]) s.push_back({i,j,v[i][j]});
    return s;
}
void build_single(Table& paths, Table& cycles, int start) {
    // start=-1 permits all paths. Otherwise anchor a cycle at its least singleton.
    auto dp = std::vector<std::array<Poly,9>>(subsets);
    if(start<0) {
        Sparse empty{{0,0,1}};
        extend(paths[0],empty,none,none);
        paths[0][0][0]=0; // nonempty path required
        for(int i=0;i<9;++i) extend(dp[1<<i][i],empty,none,i+2);
    } else dp[1<<start][start][0][0]=1;
    for(int m=1;m<subsets;++m) {
        if(start>=0 && __builtin_ctz(static_cast<unsigned>(m))!=start) continue;
        for(int i=0;i<9;++i) if(m & (1<<i)) {
            const auto s = terms(dp[m][i]);
            if(s.empty()) continue;
            if(start<0) extend(paths[m],s,i+2,none);
            else extend(cycles[m],s,i+2,start+2);
            for(int j=(start<0?0:start+1);j<9;++j) if(!(m & (1<<j))) {
                extend(dp[m|(1<<j)][j],s,i+2,j+2);
            }
        }
    }
}
void write_row(int k,int m,const Sparse& s) {
    std::cout<<k<<" "<<m;
    for(auto x:s) std::cout<<" "<<x.a<<" "<<x.b<<" "<<x.c;
    std::cout<<"\n";
}
int main() {
    // Heap allocation keeps the two matrices outside the main stack.
    auto one=new Table{}, cycles=new Table{};
    build_single(*one,*cycles,-1);
    for(int j=0;j<9;++j) build_single(*one,*cycles,j);
    std::array<Sparse,subsets> first,previous;
    for(int m=0;m<subsets;++m) {
        write_row(0,m,terms((*cycles)[m]));
        first[m]=terms((*one)[m]);
        write_row(1,m,first[m]);
    }
    delete one; delete cycles;
    previous=first;
    for(int k=2;k<=6;++k) {
        std::array<Sparse,subsets> next;
        for(int m=0;m<subsets;++m) {
            Poly coeff{};
            for(int u=m;;u=(u-1)&m) {
                for(auto x:first[u]) for(auto y:previous[m^u])
                    coeff[x.a+y.a][x.b+y.b] += x.c*y.c;
                if(!u) break;
            }
            next[m]=terms(coeff);
            write_row(k,m,next[m]);
        }
        previous=std::move(next);
    }
}
