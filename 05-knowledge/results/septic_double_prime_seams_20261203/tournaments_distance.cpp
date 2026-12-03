// Exact radius exclusion from the two 10-vertex seven-symmetric upper endpoints.
// Compile with c++ -O3 -std=c++17. The Python checker verifies attaining edit sets.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

using Board = std::array<int, 10>;
using Edge = std::pair<int, int>;
using Mask = std::uint64_t;

class RadiusSearch {
public:
    RadiusSearch(int graph_mask, int lower) : target(lower) {
        std::array<int, 4> base{};
        std::array<std::array<int, 10>, 10> edge_id{};
        int j = 0;
        for (int u = 0; u < 4; ++u) {
            for (int v = u + 1; v < 4; ++v, ++j) {
                if ((graph_mask >> j) & 1) base[v] |= 1 << u;
                else base[u] |= 1 << v;
            }
        }
        for (int u = 0; u < 10; ++u) {
            for (int v = u + 1; v < 10; ++v) {
                bool forward;
                if (v < 7) forward = v - u <= 3;
                else forward = (base[u < 7 ? 0 : u-6] >> (v-6)) & 1;
                if (forward) board[u] |= 1 << v;
                else board[v] |= 1 << u;
                edge_id[u][v] = edge_id[v][u] = static_cast<int>(edges.size());
                edges.emplace_back(u,v);
            }
        }
        for (std::size_t i = 0; i < edges.size(); ++i) {
            auto [u,v] = edges[i];
            for (int h = 0; h < 7; ++h) {
                int x = u < 7 ? (u+h)%7 : u;
                int y = v < 7 ? (v+h)%7 : v;
                translate[i][h] = Mask{1} << edge_id[x][y];
            }
        }
        assert(paths() == 7*target);
    }

    void exclude(int radius) {
        for (int k = 1; k <= radius; ++k) {
            representatives = 0;
            visited = 0;
            std::array<Mask, 7> empty{};
            search(0, k, empty);
            std::cout << target << " radius " << k << ": " << visited
                      << " labelled sets, " << representatives << " orbit tests\n";
        }
    }

private:
    Board board{};
    std::vector<Edge> edges;
    std::array<std::array<Mask, 7>, 45> translate{};
    std::array<Board, 1024> dp{};
    int target;
    unsigned representatives = 0;
    unsigned visited = 0;

    int paths() {
        for (int subset = 1; subset < 1024; ++subset) {
            for (int sites = subset; sites; sites &= sites-1) {
                int u = __builtin_ctz(sites);
                int rest = subset ^ (1 << u);
                int count = rest == 0;
                for (int next = board[u] & rest; next; next &= next-1)
                    count += dp[rest][__builtin_ctz(next)];
                dp[subset][u] = count;
            }
        }
        int total = 0;
        for (int count : dp[1023]) total += count;
        return total;
    }

    void search(int first, int left, const std::array<Mask, 7>& orbit) {
        if (left == 0) {
            ++visited;
            for (Mask other : orbit) if (other < orbit[0]) return;
            ++representatives;
            assert(paths() != target);
            return;
        }
        for (int i = first; i <= static_cast<int>(edges.size())-left; ++i) {
            auto [u,v] = edges[i];
            std::array<Mask, 7> larger;
            for (int h = 0; h < 7; ++h) larger[h] = orbit[h] | translate[i][h];
            board[u] ^= 1 << v;
            board[v] ^= 1 << u;
            search(i+1,left-1,larger);
            board[u] ^= 1 << v;
            board[v] ^= 1 << u;
        }
    }
};

int main() {
    RadiusSearch(17,593).exclude(3);
    RadiusSearch(4,827).exclude(5);
}
