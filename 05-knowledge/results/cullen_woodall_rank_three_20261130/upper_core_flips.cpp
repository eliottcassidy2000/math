// Read nauty gentourng's default row-major upper-triangular tournament words.
// Test equal-slope changes within D for the one-exit wrapper in PRIMES.md.
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
constexpr int max_order = 9;
using Rows = std::array<int, max_order>;
using Endpoints = std::array<Rows, 1 << max_order>;

int bit_index(int mask) {
    return __builtin_ctz(static_cast<unsigned>(mask));
}

struct Profile {
    int order;
    int height;
    Rows ending_weight{};
    std::array<Rows, max_order> both_weight{};

    Profile(int n, const Rows& out) : order(n), height(0) {
        const int full = (1 << n) - 1;
        Endpoints ends{}, starts{};
        std::array<int, 1 << max_order> heights{};
        heights[0] = 1;
        for (int s = 1; s <= full; ++s) {
            for (int bits = s; bits; bits &= bits-1) {
                const int i = bit_index(bits);
                const int rest = s ^ (1 << i);
                int e = !rest, b = !rest;
                for (int prev = rest & ~out[i]; prev; prev &= prev-1)
                    e += ends[rest][bit_index(prev)];
                for (int next = rest & out[i]; next; next &= next-1)
                    b += starts[rest][bit_index(next)];
                ends[s][i] = e;
                starts[s][i] = b;
                heights[s] += e;
            }
        }
        height = heights[full];
        for (int s = 1; s <= full; ++s) {
            const int rest = full ^ s;
            for (int ends_here = s; ends_here; ends_here &= ends_here-1) {
                const int i = bit_index(ends_here);
                ending_weight[i] += ends[s][i] * heights[rest];
                for (int starts_here = rest; starts_here; starts_here &= starts_here-1) {
                    const int j = bit_index(starts_here);
                    both_weight[i][j] += ends[s][i] * starts[rest][j];
                }
            }
        }
    }

    std::pair<int, int> read(int marks) const {
        int slope = 0, intercept = height;
        for (int tail = marks; tail; tail &= tail-1) {
            const int i = bit_index(tail);
            slope += ending_weight[i];
            for (int head = marks; head; head &= head-1)
                intercept -= both_weight[i][bit_index(head)];
        }
        return {slope, intercept};
    }
};

bool target(int slope) {
    if (slope == 0 || slope % 7 != 0) return false;
    const int quotient = slope/7;
    const int odd = quotient >> bit_index(quotient);
    return odd == 1 || odd == 3 || odd == 5 || odd == 7 || odd == 13 || odd == 17;
}
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    const int n = std::stoi(argv[1]);
    if (n < 2 || n > max_order) return 2;
    int graphs = 0, marked = 0, stationary = 0, changed = 0, hits = 0;
    std::string word;
    while (std::cin >> word) {
        if (static_cast<int>(word.size()) != n*(n-1)/2 ||
            word.find_first_not_of("01") != std::string::npos) return 2;
        Rows out{};
        int pos = 0;
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j < n; ++j)
                if (word[pos++] == '1') out[i] |= 1 << j;
                else out[j] |= 1 << i;
        ++graphs;
        const Profile base(n, out);
        std::vector<std::pair<int, int>> candidates;
        for (int marks = 1; marks < (1 << n); ++marks) {
            const auto [g, b] = base.read(marks);
            if (b == -7 && target(g)) candidates.emplace_back(marks, g);
        }
        marked += candidates.size();
        if (candidates.empty()) continue;
        for (int i = 0; i < n; ++i) {
            for (int j = i+1; j < n; ++j) {
                out[i] ^= 1 << j;
                out[j] ^= 1 << i;
                const Profile after(n, out);
                out[i] ^= 1 << j;
                out[j] ^= 1 << i;
                for (const auto& [marks, old_slope] : candidates) {
                    const auto [g, b] = after.read(marks);
                    if (g != old_slope) continue;
                    ++stationary;
                    if (b != -7) ++changed;
                    if (b == 7) ++hits;
                }
            }
        }
    }
    std::cout << n << ' ' << graphs << ' ' << marked << ' ' << stationary
              << ' ' << changed << ' ' << hits << '\n';
}
