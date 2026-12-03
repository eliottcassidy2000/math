// Pipe the 191536 nauty gentourng representatives of order nine into this checker.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>

constexpr int n = 9;
constexpr unsigned full = (1u << n) - 1;
using Board = std::array<unsigned,n>;
using Table = std::array<std::array<int,n>,full+1>;
struct Marked { Board board; unsigned out; };

template <std::size_t N>
using Rows = std::array<unsigned,N>;
template <std::size_t N>
using Subsets = std::array<std::array<int,N>,(1u<<N)>;

template <std::size_t N>
void paths_from(const Rows<N>& board, Subsets<N>& table) {
    for (unsigned s=1; s<(1u<<N); ++s) {
        for (unsigned sites=s; sites; sites &= sites-1) {
            int u = std::countr_zero(sites);
            unsigned rest = s ^ (1u<<u);
            int h = rest == 0;
            for (unsigned v=rest&board[u]; v; v &= v-1)
                h += table[rest][std::countr_zero(v)];
            table[s][u] = h;
        }
    }
}

void insertions(const Board& board, const Table& start, int target, std::vector<Marked>& out) {
    Board dual;
    for (int u=0; u<n; ++u) dual[u] = full ^ (1u<<u) ^ board[u];
    Table end;
    paths_from(dual,end);
    int cut[n][n] = {};
    for (unsigned s=1; s<full; ++s) {
        for (unsigned us=s; us; us &= us-1) {
            int u = std::countr_zero(us);
            for (unsigned vs=full^s; vs; vs &= vs-1) {
                int v = std::countr_zero(vs);
                cut[u][v] += end[s][u] * start[full^s][v];
            }
        }
    }
    for (unsigned mask=0; mask<=full; ++mask) {
        int h = 0;
        for (int u=0; u<n; ++u) {
            if (mask >> u & 1u) { h += start[full][u]; continue; }
            h += end[full][u];
            for (unsigned vs=mask; vs; vs &= vs-1)
                h += cut[u][std::countr_zero(vs)];
        }
        if (h == target) out.push_back({board,mask});
    }
}

template <std::size_t N>
Rows<N+1> add_vertex(const Rows<N>& board, unsigned beats) {
    Rows<N+1> child{};
    for (unsigned i=0; i<N; ++i)
        child[i] = board[i] | ((beats & (1u<<i)) ? 0u : (1u<<N));
    child[N] = beats;
    return child;
}

template <std::size_t N>
int height(const Rows<N>& board) {
    Subsets<N> counts;
    paths_from(board,counts);
    return std::accumulate(counts.back().begin(),counts.back().end(),0);
}

// Replace one old site by two transitive twins on both sides of an insertion.
// A relabelling preserving the added site and the prospective clone site
// preserves both the size of its contact mask and the indicated contact bit.
using Signature = std::pair<int,int>;
std::set<Signature> twin_signatures(const std::vector<Marked>& cases) {
    std::set<Signature> keys;
    for (const auto& [small,mask]: cases) {
        auto large = add_vertex(small,mask);
        for (int v=0; v<n; ++v) {
            int lo = height(add_vertex(small,small[v]));
            int hi = height(add_vertex(large,large[v]));
            if (hi == 7*lo)
                keys.emplace(std::popcount(mask),(mask>>v)&1u);
        }
    }
    return keys;
}

int distance(const Marked& a, const Marked& b) {
    if (std::popcount(a.out) != std::popcount(b.out)) return 37;
    std::array<int,n> perm;
    std::iota(perm.begin(),perm.end(),0);
    int best=37;
    do {
        unsigned mask=0;
        for (int i=0; i<n; ++i) mask |= ((b.out >> perm[i]) & 1u) << i;
        if (a.out != mask) continue;
        int d=0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j)
            d += ((a.board[i] >> j) ^ (b.board[perm[i]] >> perm[j])) & 1u;
        best=std::min(best,d);
    } while (std::next_permutation(perm.begin(),perm.end()));
    return best;
}

int main() {
    Table start;
    std::vector<Marked> sources, targets;
    std::string word;
    int total=0;
    while (std::cin >> word) {
        if (word.size()!=n*(n-1)/2) return 1;
        Board board{};
        int bit=0;
        for (int i=0; i<n; ++i) for (int j=i+1; j<n; ++j) {
            if (word[bit++]=='1') board[i] |= 1u<<j;
            else board[j] |= 1u<<i;
        }
        ++total;
        paths_from(board,start);
        int h=std::accumulate(start[full].begin(),start[full].end(),0);
        if (h==113) insertions(board,start,791,sources);
        if (h==313) insertions(board,start,2191,targets);
    }
    int best=37;
    for (const auto& a:sources) for (const auto& b:targets)
        best=std::min(best,distance(a,b));
    std::cout << total << " boards; " << sources.size() << " and " << targets.size()
              << " successful masks; minimum distance " << best << '\n';
    auto early = twin_signatures(sources), late = twin_signatures(targets);
    for (const auto& keys : {early,late}) {
        std::cout << "clone-compatible signatures:";
        for (auto [weight,contact] : keys) std::cout << " (" << weight << "," << contact << ")";
        std::cout << '\n';
    }
    bool clones = early == std::set<Signature>{{4,0},{5,1}}
               && late == std::set<Signature>{{3,0},{4,1},{5,0},{6,1}};
    return !(clones && total==191536 && sources.size()==10 && targets.size()==16 && best==5);
}
