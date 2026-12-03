// Exact radius-four neighborhoods of the named fourteen-site Fermat board.
// Integer gradients count all possible last arc reversals from a partial edit.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <iterator>
#include <utility>
#include <vector>

constexpr int order = 14;
constexpr int full = (1 << order) - 1;
constexpr int pairs = order*(order-1)/2;
using Board = std::array<int, order>;
using Count = std::uint64_t;
using Row = std::array<Count, order>;

class FermatRadius {
public:
    FermatRadius() {
        const std::array<int,8> quotient{190,220,248,240,96,194,129,16};
        const std::array<int,7> outside{0,1,3,4,5,6,7};
        int index = 0;
        for (int x=0; x<order; ++x) {
            for (int y=x+1; y<order; ++y) {
                edge[index] = {x,y};
                id[x][y] = id[y][x] = index++;
                bool forward;
                if (y < 7) forward = y-x <= 3;
                else forward = (quotient[x < 7 ? 2 : outside[x-7]] >> outside[y-7]) & 1;
                if (forward) source[x] |= 1<<y;
                else source[y] |= 1<<x;
            }
        }
    }

    void search() {
        for (int depth=0; depth<4; ++depth) {
            std::vector<bool> chosen(pairs);
            std::fill(chosen.end()-depth,chosen.end(),true);
            unsigned representatives = 0;
            do {
                std::vector<int> prefix;
                for (int i=0; i<pairs; ++i) if (chosen[i]) prefix.push_back(i);
                if (!canonical(prefix)) continue;
                ++representatives;
                Board board = source;
                for (int i : prefix) {
                    auto [x,y] = edge[i];
                    board[x] ^= 1<<y;
                    board[y] ^= 1<<x;
                }
                std::array<Count,pairs> values;
                Count height = neighbors(board,values);
                if (depth == 0) assert(height == 458759);
                for (int i=0; i<pairs; ++i) {
                    if (chosen[i]) continue;
                    for (int t=0; t<3; ++t)
                        if (values[i]==targets[t]) {
                            first[t] = std::min(first[t],depth+1);
                            std::vector<int> hit(prefix);
                            hit.push_back(i);
                            for (int h=0; h<7; ++h) hits[t].insert(translate(hit,h));
                        }
                }
            } while (std::next_permutation(chosen.begin(),chosen.end()));
            std::cout << "Radius " << depth+1 << ", prefix representatives " << representatives << '\n';
        }
        assert((first == std::array<int,3>{5,4,4}));
        assert(hits[0].empty() && hits[1].size()==14 && hits[2].size()==7);
        int max_shared = 0;
        Count least_error = full * 100;
        for (const auto& d : hits[1]) {
            for (const auto& g : hits[2]) {
                std::vector<int> symmetric_difference;
                std::set_symmetric_difference(d.begin(),d.end(),g.begin(),g.end(),
                                              std::back_inserter(symmetric_difference));
                max_shared = std::max(max_shared,(8-static_cast<int>(symmetric_difference.size()))/2);
                Board board = source;
                for (int j : symmetric_difference) {
                    auto [x,y]=edge[j];
                    board[x]^=1<<y; board[y]^=1<<x;
                }
                std::array<Count,pairs> unused;
                Count actual=neighbors(board,unused);
                Count error = actual>65537 ? actual-65537 : 65537-actual;
                least_error=std::min(least_error,error);
            }
        }
        assert(max_shared==1 && least_error==15964);
        std::cout << "65537 absent through radius four; 65539 and 458761 both first occur at four.\n";
    }

private:
    Board source{};
    std::array<std::pair<int,int>,pairs> edge{};
    int id[order][order]{};
    std::array<Count,3> targets{65537,65539,458761};
    std::array<int,3> first{5,5,5};
    static Row dp[2][full+1];
    std::array<std::set<std::vector<int>>,3> hits;

    std::vector<int> translate(const std::vector<int>& set, int h) const {
        std::vector<int> other;
        for (int i : set) {
            auto [x,y] = edge[i];
            int a = x<7 ? (x+h)%7 : x;
            int b = y<7 ? (y+h)%7 : y;
            other.push_back(id[a][b]);
        }
        std::sort(other.begin(),other.end());
        return other;
    }

    bool canonical(const std::vector<int>& prefix) const {
        for (int h=1; h<7; ++h) if (translate(prefix,h) < prefix) return false;
        return true;
    }

    Count neighbors(const Board& board, std::array<Count,pairs>& values) const {
        Board directions[2] = {board,board};
        for (int v=0; v<order; ++v) directions[1][v] ^= full^(1<<v);
        for (int dir=0; dir<2; ++dir) {
            for (int mask=1; mask<=full; ++mask) {
                for (int bits=mask; bits; bits&=bits-1) {
                    int v=__builtin_ctz(bits), rest=mask^(1<<v);
                    Count ways = rest==0;
                    for (int n=directions[dir][v]&rest; n; n&=n-1)
                        ways += dp[dir][rest][__builtin_ctz(n)];
                    dp[dir][mask][v] = ways;
                }
            }
        }
        Count total = 0;
        for (Count x : dp[0][full]) total += x;
        Count gradient[order][order]{};
        for (int left=1; left<full; ++left) {
            int right=full^left;
            for (int tail=left; tail; tail&=tail-1) {
                int i=__builtin_ctz(tail);
                Count initial=dp[1][left][i];
                if (!initial) continue;
                for (int head=right; head; head&=head-1) {
                    int j=__builtin_ctz(head);
                    gradient[i][j] += initial*dp[0][right][j];
                }
            }
        }
        for (int i=0; i<pairs; ++i) {
            auto [u,v]=edge[i];
            if (!(board[u]>>v&1)) std::swap(u,v);
            values[i]=total-gradient[u][v]+gradient[v][u];
        }
        return total;
    }
};

Row FermatRadius::dp[2][full+1]{};

int main() {
    FermatRadius scanner;
    scanner.search();
}
