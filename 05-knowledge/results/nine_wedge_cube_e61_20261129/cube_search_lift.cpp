// Read S rows from cube_search.cpp. x_i=1 means old vertex i beats the new one.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#include "cube_search_ears.hpp"

using Word = std::uint64_t;

Table extension_heights(Word t, int n) {
    Table out(n);
    for (int i = 0, k = 0; i < n; ++i) for (int j = i+1; j < n; ++j,++k) {
        if ((t>>k)&1) out[j] |= 1<<i;
        else out[i] |= 1<<j;
    }
    return contact_heights_from_rows(out);
}

bool strongly_connected(Word t, int n) {
    Table reach(n);
    for (int i=0; i<n; ++i) reach[i]=1<<i;
    for (int i=0,k=0; i<n; ++i) for (int j=i+1; j<n; ++j,++k) {
        if ((t>>k)&1) reach[j]|=1<<i;
        else reach[i]|=1<<j;
    }
    for (int j=0; j<n; ++j) for (int i=0; i<n; ++i) if ((reach[i]>>j)&1) reach[i]|=reach[j];
    return std::all_of(reach.begin(),reach.end(),[n](int x){return x==(1<<n)-1;});
}

int main(int argc, char** argv) {
    bool print_words=argc>1 && std::string(argv[1])=="--words";
    long long tested=0, squares=0, cubes=0, strong=0, nontrivial_strong=0;
    std::map<std::pair<int,int>,int> changed;
    int best_matches=0, minimum_error=1000000, bottom_triangles=0;
    std::string marker,s;
    int n,h,a,b;
    while (std::cin>>marker && marker=="S") {
        std::cin>>n>>h>>s>>a>>b;
        if (n<5 || n>10 || (int)s.size()!=n*(n-1)/2) return 2;
        Word t=0, e=Word(1)<<a, f=Word(1)<<b;
        for (int i=0; i<(int)s.size(); ++i) if (s[i]=='0') t|=Word(1)<<i;
        Table g[4];
        for (int j=0; j<4; ++j) g[j]=extension_heights(t^(j&1?e:0)^(j&2?f:0),n);
        int limit=1<<n;
        for (int j=0; j<4; ++j) {
            assert(g[j][0]==h+2*__builtin_popcount(static_cast<unsigned>(j)));
            assert(g[j][0]==g[j][limit-1]);
        }
        tested+=limit;
        Table surviving;
        for (int x=0; x<limit; ++x) {
            if (g[1][x]!=g[0][x]+2 || g[2][x]!=g[0][x]+2 || g[3][x]!=g[0][x]+4) continue;
            surviving.push_back(x);
            if (print_words) std::cout<<"L "<<n<<' '<<s<<' '<<a<<' '<<b<<' '<<x<<' '<<g[0][x]<<'\n';
            if (g[0][x]!=h) ++changed[{h,g[0][x]}];
        }
        squares+=surviving.size();
        if (strongly_connected(t,n)) {
            ++strong;
            nontrivial_strong+=surviving.size()-2;
        }
        for (int k=0; k<(int)s.size()+n; ++k) {
            if (k==a || k==b) continue;
            bool fresh=k>=(int)s.size();
            Table top[4];
            if (!fresh) for (int j=0; j<4; ++j) {
                top[j]=extension_heights(t^(j&1?e:0)^(j&2?f:0)^(Word(1)<<k),n);
            }
            if (!fresh) {
                int matches=0,error=0;
                for (int j=0; j<4; ++j) {
                    int gain=top[j][0]-g[j][0];
                    matches+=gain==2;
                    error+=std::abs(gain-2);
                }
                if (k>b && top[0][0]==g[0][0]+2 && top[1][0]==g[1][0]+2
                        && top[2][0]==g[2][0]+2) ++bottom_triangles;
                best_matches=std::max(best_matches,matches);
                minimum_error=std::min(minimum_error,error);
            }
            for (int x:surviving) {
                bool valid=true;
                for (int j=0; j<4 && valid; ++j) {
                    int value=fresh ? g[j][x^(1<<(k-s.size()))] : top[j][x];
                    valid=value==g[j][x]+2;
                }
                if (valid) ++cubes;
            }
        }
    }
    if (!tested) return 1;
    std::cout<<"tested "<<tested<<" retained "<<squares<<" cubes "<<cubes
        <<" strong_bases "<<strong<<" mixed_strong_contacts "<<nontrivial_strong<<'\n';
    std::cout<<"base_triples "<<bottom_triangles<<" max_matches "<<best_matches<<" min_l1 "<<minimum_error<<'\n';
    for (const auto& [pair,count]:changed) {
        std::cout<<"shift "<<pair.first<<" to "<<pair.second<<" multiplicity "<<count<<'\n';
    }
}
