// Read all unlabelled tournaments of each indicated order from nauty gentourng -q.
// Check the strong 161 cores and extend every eligible nine-vertex deletion.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Rows = std::array<int, 10>;
using PairWeights = std::array<std::array<int, 9>, 9>;
const Rows exception = {510,508,504,368,992,448,384,8,128,495};

int size_of(int set) { return __builtin_popcount(static_cast<unsigned>(set)); }
int first_in(int set) { return __builtin_ctz(static_cast<unsigned>(set)); }

int continuations(const Rows& rows, int last, int remaining, int limit) {
    if (!remaining) return 1;
    int result = 0;
    for (int next = rows[last] & remaining; next && result < limit; next &= next-1) {
        const int v = first_in(next);
        result += continuations(rows, v, remaining ^ (1 << v), limit-result);
    }
    return result;
}

int height(const Rows& rows, int set, int limit) {
    if (!set) return 1;
    int result = 0;
    for (int starts = set; starts && result < limit; starts &= starts-1) {
        const int u = first_in(starts);
        result += continuations(rows, u, set ^ (1 << u), limit-result);
    }
    return result;
}

bool contains_23(const Rows& rows, int full) {
    for (int s = 1; s <= full; ++s)
        if (size_of(s) == 6 && height(rows, s, 24) == 23) return true;
    return false;
}

bool strong(const Rows& rows, int n) {
    const int full = (1 << n)-1;
    for (int i = 0; i < n; ++i) {
        int seen = 0, reachable = 1 << i;
        while (seen != reachable) {
            const int v = first_in(reachable ^ seen);
            seen |= 1 << v;
            reachable |= rows[v];
        }
        if (seen != full) return false;
    }
    return true;
}

bool same_as_exception(const Rows& rows, std::vector<int>& mapped, int used) {
    int u = static_cast<int>(mapped.size());
    if (u == 10) return true;
    for (int i = 0; i < 10; ++i) {
        if ((used & (1 << i)) || size_of(rows[u]) != size_of(exception[i])) continue;
        bool compatible = true;
        for (int j = 0; j < u; ++j)
            if (((rows[u] >> j) & 1) != ((exception[i] >> mapped[j]) & 1)) {
                compatible = false;
                break;
            }
        if (!compatible) continue;
        mapped.push_back(i);
        if (same_as_exception(rows, mapped, used | (1 << i))) return true;
        mapped.pop_back();
    }
    return false;
}

void even_paths(const Rows& rows, const std::array<int,512>& induced, PairWeights& weights,
                int start, int last, int used) {
    const int unused = 511 ^ used;
    if (!(size_of(used) % 2)) weights[start][last] += induced[unused];
    for (int next = rows[last] & unused; next; next &= next-1) {
        const int v = first_in(next);
        even_paths(rows, induced, weights, start, v, used | (1 << v));
    }
}

int extend(const Rows& parent) {
    std::array<int,512> induced;
    for (int s = 0; s < 512; ++s) induced[s] = height(parent, s, 1000000);
    PairWeights weights{};
    for (int i = 0; i < 9; ++i) even_paths(parent, induced, weights, i, i, 1 << i);
    int hits = 0;
    for (int out = 0; out < 512; ++out) {
        int h = induced[511];
        for (int from = out; from; from &= from-1)
            for (int to = 511 ^ out; to; to &= to-1)
                h += 2 * weights[first_in(from)][first_in(to)];
        if (h != 161) continue;
        Rows child = parent;
        child[9] = out;
        for (int i = 0; i < 9; ++i) if (!(out & (1 << i))) child[i] |= 512;
        if (height(child, 1023, 162) != 161) throw std::runtime_error("apex cut disagrees");
        if (!strong(child, 10)) continue;
        std::vector<int> match;
        if (contains_23(child, 1023) || !same_as_exception(child, match, 0))
            throw std::runtime_error("unaccounted strong ten-class");
        ++hits;
    }
    return hits;
}

int main(int argc, char** argv) {
    if (argc != 2) return 1;
    const int n = std::stoi(argv[1]);
    if (n < 7 || n > 9) return 1;
    int input = 0, bounded = 0, strong_161 = 0, ten_hits = 0;
    std::string line;
    while (std::cin >> line) {
        if (static_cast<int>(line.size()) != n*(n-1)/2) throw std::runtime_error("bad order");
        Rows rows{};
        int k = 0;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            if (line[k] == '1') rows[i] |= 1 << j;
            else if (line[k] == '0') rows[j] |= 1 << i;
            else throw std::runtime_error("expected upper-triangle bits");
            ++k;
        }
        ++input;
        const int full = (1 << n)-1, h = height(rows, full, 162);
        if (h > 161) continue;
        ++bounded;
        if (h == 161 && strong(rows, n)) {
            if (!contains_23(rows, full)) throw std::runtime_error("missing six-vertex core");
            ++strong_161;
        }
        if (n == 9) ten_hits += extend(rows);
    }
    const int sizes[] = {456,6880,191536};
    const int counts[] = {0,12,6};
    if (input != sizes[n-7] || strong_161 != counts[n-7] ||
        (n == 9 && (bounded != 2746 || ten_hits != 10)))
        throw std::runtime_error("incomplete or unexpected census");
    std::cout << "order " << n << ", all classes " << input << ", strong H161 " << strong_161;
    if (n == 9) std::cout << ", parents " << bounded << ", strong flagged children " << ten_hits;
    std::cout << '\n';
}
