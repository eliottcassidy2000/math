// Emit all cyclic decks and absolute heights for a canonical labeling of each raw cut table.
// The companion Python verifier checks the census and optimal probe depths.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Rows = std::vector<int>;
using Deck = std::uint64_t;
using Outcomes = std::set<std::pair<Deck, int>>;
using Fingerprint = std::array<unsigned char, 81>;

int rank_block(const Rows& rows, int left, int right) {
    std::array<int, 8> basis{};
    int rank = 0;
    for (int v = 0; v < int(rows.size()); ++v) {
        if (!((left >> v) & 1)) continue;
        int row = rows[v] & right;
        while (row) {
            const int j = __builtin_ctz(static_cast<unsigned>(row));
            if (basis[j]) {
                row ^= basis[j];
            } else {
                basis[j] = row;
                ++rank;
                break;
            }
        }
    }
    return rank;
}

int height(const Rows& rows) {
    const int n = rows.size(), full = (1 << n) - 1;
    std::array<std::array<int, 8>, 256> count{};
    for (int i = 0; i < n; ++i) count[1 << i][i] = 1;
    for (int mask = 1; mask <= full; ++mask) {
        for (int i = 0; i < n; ++i) {
            if (!count[mask][i]) continue;
            for (int out = rows[i] & ~mask; out; out &= out-1) {
                int j = __builtin_ctz(static_cast<unsigned>(out));
                count[mask | (1 << j)][j] += count[mask][i];
            }
        }
    }
    return std::accumulate(count[full].begin(), count[full].end(), 0);
}

Deck cyclic_deck(const Rows& rows, const Rows& order) {
    Deck result = 0;
    int bit = 0;
    for (int i = 0; i < int(order.size()); ++i)
        for (int j = i+1; j < int(order.size()); ++j)
            for (int k = j+1; k < int(order.size()); ++k, ++bit) {
                const int x = (rows[order[i]] >> order[j]) & 1;
                const int y = (rows[order[j]] >> order[k]) & 1;
                const int z = (rows[order[k]] >> order[i]) & 1;
                if (x == y && y == z) result |= Deck(1) << bit;
            }
    return result;
}

std::pair<std::string, Outcomes> canonical(const Rows& rows) {
    const int n = rows.size(), total = 1 << n, h = height(rows);
    std::array<unsigned char, 256> entropy{};
    for (int left = 1; left < total/2; ++left) {
        const int right = (total-1) ^ left;
        entropy[left] = entropy[right] = rank_block(rows, left, right) + rank_block(rows, right, left);
    }
    std::vector<std::pair<Fingerprint,int>> colors;
    for (int v = 0; v < n; ++v) {
        Fingerprint f{};
        for (int s = 1; s < total; ++s) {
            if ((s >> v) & 1) ++f[9*__builtin_popcount(static_cast<unsigned>(s)) + entropy[s]];
        }
        colors.emplace_back(f, v);
    }
    std::sort(colors.begin(), colors.end());
    Rows order(n), starts;
    for (int i = 0; i < n; ++i) {
        order[i] = colors[i].second;
        if (!i || colors[i-1].first != colors[i].first) starts.push_back(i);
    }
    starts.push_back(n);
    std::string best;
    Outcomes candidates;
    for (;;) {
        std::array<int, 128> translate{};
        std::string key;
        key.reserve(total/2-1);
        for (int s = 1; s < total/2; ++s) {
            int v = __builtin_ctz(static_cast<unsigned>(s));
            translate[s] = translate[s & (s-1)] | (1 << order[v]);
            key.push_back(static_cast<char>(entropy[translate[s]]));
        }
        if (best.empty() || key <= best) {
            if (key != best) {
                best = key;
                candidates.clear();
            }
            candidates.emplace(cyclic_deck(rows, order), h);
        }
        bool more = false;
        for (int i = int(starts.size())-2; i >= 0; --i) {
            if (std::next_permutation(order.begin()+starts[i], order.begin()+starts[i+1])) {
                more = true;
                break;
            }
        }
        if (!more) break;
    }
    return {best, candidates};
}

int main(int argc, char** argv) {
    if (argc != 3) throw std::invalid_argument("usage: entropy_check 7|8 path/to/tournaments8.txt");
    const int n = std::stoi(argv[1]);
    if (n != 7 && n != 8) throw std::invalid_argument("supported orders: 7, 8");
    std::ifstream input(argv[2]);
    if (!input) throw std::runtime_error("tournament corpus unreadable");
    int nclasses = 0;
    std::map<std::string, Outcomes> fibers;
    for (std::string line; std::getline(input, line); ) {
        std::istringstream fields(line);
        Rows rows;
        for (int value; fields >> value; ) rows.push_back(value);
        if (rows.size() != 8) throw std::runtime_error("malformed corpus row");
        if (n == 7) {
            auto it = std::find(rows.begin(), rows.end(), 0);
            if (it == rows.end()) continue;
            int sink = it - rows.begin();
            rows.erase(it);
            for (int& r : rows) r = (r & ((1 << sink)-1)) | ((r >> (sink+1)) << sink);
        }
        ++nclasses;
        auto [key, outcomes] = canonical(rows);
        fibers[key].insert(outcomes.begin(), outcomes.end());
    }
    if (nclasses != (n == 7 ? 456 : 6880)) throw std::runtime_error("incorrect input class count");
    for (const auto& [key, outcomes] : fibers) {
        for (const auto& [deck, h] : outcomes) std::cout << deck << ':' << h << ' ';
        std::cout << '\n';
    }
}
