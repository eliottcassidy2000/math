// Minimal number of individual digits in the formal count model at n=33.
// A candidate set of omitted positions must contain no complete difference.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Word = std::uint64_t;
using Family = std::vector<Word>;
constexpr Word m = Word{1} << 27;
constexpr Word useful = (Word{1} << 34)-3;  // all except bit 1
constexpr Word omitted = Word{1719091200} << 2;
static_assert((omitted & useful)==omitted);
Word nodes = 0;
int weight(Word x) { return __builtin_popcountll(x); }
void require(bool b) { if (!b) throw std::logic_error("sparse digit control"); }

// Each live edge must have a digit selected from it. Test whether we can
// leave at least twelve positions unselected. The search ordering is optional.
bool possible(Word pool, int skipped, const Family& edges) {
    ++nodes;
    if (skipped+weight(pool)<12) return false;
    if (edges.empty()) return true;
    Word forced=0;
    std::array<Word,34> score{};
    for (Word row : edges) {
        Word rest=row & pool;
        if (!rest) return false;
        if (weight(rest)==1) forced |= rest;
        const Word amount=Word{1} << (7-weight(rest));
        for (Word v=rest;v;v&=v-1)
            score[__builtin_ctzll(v)] += amount;
    }
    if (forced) {
        Family live;
        for (Word row:edges) if (!(row & forced)) live.push_back(row);
        return possible(pool & ~forced, skipped, live);
    }
    const Word x=Word{1} << (std::max_element(score.begin(),score.end())-score.begin());
    require(x&pool);
    Family live;
    for (Word row:edges) if (!(row&x)) live.push_back(row);
    return possible(pool^x,skipped,live) || possible(pool^x,skipped+1,edges);
}

int main() {
    Family edges;
    Word v=1;
    require(weight(omitted)==11);
    for (Word r=2;r<=9*m/8;++r) {
        v=(3*v+1)&((Word{1}<<34)-1);
        const Word difference=v^1;
        require(!(difference & 2) && (difference & (useful^omitted)));
        if (r<=m && weight(difference)<=7) edges.push_back(difference);
    }
    require(!possible(useful,0,edges));
    std::cout<<"obstructions "<<edges.size()<<", search nodes "<<nodes
             <<", optimum "<<weight(useful^omitted)<<"\n";
}
