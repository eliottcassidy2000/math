// Test every sufficiently low strong corner. Canonicalize strong one-vertex
// extensions retained by the inherited Moon deletion and insertion theorem.
#include "cube_search_ears.hpp"
#include <nauty/nautinv.h>

#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <unordered_map>

struct Key {
    std::uint64_t lo=0, hi=0;
    bool operator==(const Key& k) const {return lo==k.lo && hi==k.hi;}
    explicit Key(const Table& rows) {
        int bit=0, n=rows.size();
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j,++bit) {
            if ((rows[i]>>j)&1) (bit<64?lo:hi) |= std::uint64_t(1)<<(bit%64);
        }
    }
    Table rows(int n) const {
        Table out(n);
        int bit=0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j,++bit) {
            if (((bit<64?lo:hi)>>(bit%64))&1) out[i]|=1<<j;
            else out[j]|=1<<i;
        }
        return out;
    }
};
struct Hash {
    std::size_t operator()(const Key& k) const {return k.lo^(k.hi*0x9e3779b97f4a7c15ULL);}
};
using Catalog=std::unordered_map<Key,int,Hash>;

Key canonical(const Table& a) {
    int n=a.size();
    assert(n>=1 && n<=16);
    graph g[16]={}, can[16];
    int lab[16],ptn[16],orbits[16];
    for (int i=0; i<n; ++i) for (int b=a[i]; b; b&=b-1) ADDONEARC(g,i,first(b),1);
    static DEFAULTOPTIONS_DIGRAPH(opts);
    opts.getcanon=TRUE;
    statsblk stats;
    densenauty(g,lab,ptn,orbits,&opts,&stats,1,n,can);
    Table rows(n);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) if (ISELEMENT(can+i,j)) rows[i]|=1<<j;
    return Key(rows);
}

Table restrict_to(const Table& a, int mask) {
    Table vertices, result;
    for (int b=mask; b; b&=b-1) vertices.push_back(first(b));
    result.resize(vertices.size());
    for (int i=0; i<(int)vertices.size(); ++i) for (int j=0; j<(int)vertices.size(); ++j) {
        if ((a[vertices[i]]>>vertices[j])&1) result[i]|=1<<j;
    }
    return result;
}

int bounded_height(const Table& rows, const std::vector<Catalog>& levels, int limit) {
    int n=rows.size(), remaining=(1<<n)-1, h=1;
    Table reach=rows;
    for (int i=0;i<n;++i) reach[i]|=1<<i;
    for (int j=0;j<n;++j) for (int i=0;i<n;++i) if ((reach[i]>>j)&1) reach[i]|=reach[j];
    while (remaining) {
        int root=first(remaining), component=0;
        for (int b=remaining; b; b&=b-1) {
            int i=first(b);
            if (((reach[i]>>root)&1) && ((reach[root]>>i)&1)) component|=1<<i;
        }
        remaining^=component;
        int m=__builtin_popcount(static_cast<unsigned>(component));
        if (m==1) continue;
        auto key=canonical(m==n?rows:restrict_to(rows,component));
        auto it=levels[m].find(key);
        if (it==levels[m].end() || h>limit/it->second) return limit+100;
        h*=it->second;
    }
    return h;
}

void toggle(Table& rows, int i, int j) {rows[i]^=1<<j; rows[j]^=1<<i;}

struct Change {int i,j,gain;};

int main(int argc,char** argv) {
    int limit=argc>1?std::atoi(argv[1]):625;
    if (limit<225 || limit>2053) return 2;
    std::vector<Catalog> levels(17);
    levels[3].emplace(canonical({2,4,1}),3);
    for (int n=3; !levels[n].empty(); ++n) {
        int candidates=0, cubes=0;
        for (const auto& [key,h]:levels[n]) {
            auto rows=key.rows(n);
            if (n>=11) {
                std::vector<Change> moves;
                for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
                    toggle(rows,i,j);
                    int gain=bounded_height(rows,levels,limit)-h;
                    if (std::abs(gain)==2) moves.push_back({i,j,gain});
                    toggle(rows,i,j);
                }
                if (moves.size()>=3) ++candidates;
                int count=moves.size();
                std::vector<std::vector<bool>> pair(count,std::vector<bool>(count));
                for (int a=0;a<count;++a) for (int b=a+1;b<count;++b) {
                    auto x=moves[a], y=moves[b];
                    toggle(rows,x.i,x.j); toggle(rows,y.i,y.j);
                    pair[a][b]=bounded_height(rows,levels,limit)==h+x.gain+y.gain;
                    toggle(rows,y.i,y.j); toggle(rows,x.i,x.j);
                }
                for (int a=0;a<count;++a) for (int b=a+1;b<count;++b) if (pair[a][b]) {
                    for (int c=b+1;c<count;++c) if (pair[b][c] && pair[a][c]) {
                        auto x=moves[a], y=moves[b], z=moves[c];
                        for (auto move:{x,y,z}) toggle(rows,move.i,move.j);
                        if (bounded_height(rows,levels,limit)==h+x.gain+y.gain+z.gain) ++cubes;
                        for (auto move:{x,y,z}) toggle(rows,move.i,move.j);
                    }
                }
            }
            auto heights=contact_heights_from_rows(rows);
            int full=(1<<n)-1;
            assert(heights[0]==h && heights[full]==h);
            for (int x=1;x<full;++x) if (heights[x]<=limit) {
                Table child=rows;
                for (int i=0;i<n;++i) if ((x>>i)&1) child[i]|=1<<n;
                child.push_back(full^x);
                auto [it,fresh]=levels[n+1].emplace(canonical(child),heights[x]);
                assert(it->second==heights[x]);
            }
        }
        std::cout<<"order "<<n<<" strong "<<levels[n].size();
        if (n>=11) std::cout<<" three_single_candidates "<<candidates<<" cube_incidences "<<cubes;
        std::cout<<std::endl;
    }
}
