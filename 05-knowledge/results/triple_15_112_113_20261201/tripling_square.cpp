// Exhaust the bounded strong-component cases in TRIPLING.md. Compile with C++20.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>

using Board = std::vector<unsigned>;
const Board seed{2, 40, 3, 5, 15, 29};

void require(bool condition, const char* message) {
    if (!condition) { std::cerr << message << '\n'; std::exit(1); }
}

int paths(const Board& out) {
    // The largest tested board has 12 vertices, so even 12! fits in int.
    static int end[1 << 12][12];
    unsigned full = (1u << out.size()) - 1;
    for (unsigned set = 1; set <= full; ++set) {
        for (unsigned sites = set; sites; sites &= sites - 1) {
            int v = std::countr_zero(sites);
            unsigned rest = set ^ (1u << v);
            int ways = rest == 0;
            for (unsigned pred = rest & ~out[v]; pred; pred &= pred - 1)
                ways += end[rest][std::countr_zero(pred)];
            end[set][v] = ways;
        }
    }
    return std::accumulate(end[full], end[full] + out.size(), 0);
}

bool strong(const Board& out) {
    unsigned full = (1u << out.size()) - 1;
    for (unsigned start = 0; start < out.size(); ++start) {
        unsigned reached = 1u << start, frontier = reached;
        while (frontier) {
            int v = std::countr_zero(frontier);
            frontier &= frontier - 1;
            unsigned fresh = out[v] & ~reached;
            frontier |= fresh;
            reached |= fresh;
        }
        if (reached != full) return false;
    }
    return true;
}

Board extend(Board out, unsigned beats) {
    unsigned bit = 1u << out.size();
    for (unsigned i = 0; i < out.size(); ++i)
        if (!(beats & (1u << i))) out[i] |= bit;
    out.push_back(beats);
    return out;
}

Board padded(int n, int before, bool converse) {
    Board out(n);
    for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
        bool forward = true;
        if (i >= before && j < before + 6)
            forward = bool((seed[i-before] >> (j-before)) & 1u) != converse;
        if (forward) out[i] |= 1u << j;
        else out[j] |= 1u << i;
    }
    return out;
}

void certify_small_bases() {
    // Test every labelled board on at most six vertices against the two orbits.
    std::set<Board> orbit;
    std::array<int, 6> p{0,1,2,3,4,5};
    do {
        for (bool converse : {false, true}) {
            Board out(6);
            for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j)
                if (i != j && (bool((seed[p[i]] >> p[j]) & 1u) != converse))
                    out[i] |= 1u << j;
            orbit.insert(out);
        }
    } while (std::next_permutation(p.begin(), p.end()));
    require(orbit.size() == 1440, "expected two rigid six-site orbits");
    for (int n = 1; n <= 6; ++n) {
        unsigned limit = 1u << (n * (n-1) / 2);
        for (unsigned code = 0; code < limit; ++code) {
            Board out(n);
            int bit = 0;
            for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j, ++bit) {
                if (code & (1u << bit)) out[i] |= 1u << j;
                else out[j] |= 1u << i;
            }
            require((paths(out) == 19) == orbit.contains(out), "unaccounted base");
        }
    }
}

int main() {
    certify_small_bases();
    const int candidates[] = {8,20,40,68,104}, squares[] = {0,0,4,12,24};
    for (int n = 6; n <= 10; ++n) {
        int pairs = 0, hits = 0, strong_tops = 0, strong_septuples = 0;
        for (bool converse : {false,true}) for (int left = 0; left <= n-6; ++left) {
            Board base = padded(n, left, converse);
            std::vector<unsigned> triples, septuples;
            for (unsigned mask = 0; mask < (1u << n); ++mask) {
                Board child = extend(base, mask);
                int h = paths(child);
                if (h == 57) triples.push_back(mask);
                if (h == 133) {
                    septuples.push_back(mask);
                    strong_septuples += strong(child);
                }
            }
            for (unsigned x : triples) for (unsigned y : septuples)
                for (unsigned direction = 0; direction < 2; ++direction) {
                    ++pairs;
                    Board top = extend(extend(base, x), y | (direction << n));
                    if (paths(top) == 399) { ++hits; strong_tops += strong(top); }
                }
        }
        std::cout << n << ' ' << pairs << ' ' << hits << ' ' << strong_tops
                  << ' ' << strong_septuples << '\n';
        require(pairs == candidates[n-6] && hits == squares[n-6] && strong_tops == 0,
                "two-vertex census mismatch");
        require(strong_septuples == (n == 6 ? 2 : 0), "single-vertex census mismatch");
    }
}
