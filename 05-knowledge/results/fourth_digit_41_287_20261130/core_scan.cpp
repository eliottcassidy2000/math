// Scan nauty gentourng's ordinary tournament words for exact two-mark responses.
#include <array>
#include <cstdlib>
#include <iostream>
#include <string>

namespace {
constexpr int max_order = 10;
using Endpoints = std::array<int, max_order>;
struct Profile {
    std::array<Endpoints, 1 << max_order> start{}, finish{};
    std::array<int, 1 << max_order> count{};
    Endpoints out{}, rooted{};
    int order, full;

    explicit Profile(int n) : order(n), full((1 << n)-1) {}

    void read(const std::string& word) {
        out.fill(0);
        int edge = 0;
        for (int i = 0; i < order; ++i) {
            for (int j = i+1; j < order; ++j) {
                if (word[edge++] == '1') out[i] |= 1 << j;
                else out[j] |= 1 << i;
            }
        }
        count[0] = 1;
        for (int mask = 1; mask <= full; ++mask) {
            count[mask] = 0;
            for (int bits = mask; bits; bits &= bits-1) {
                int i = __builtin_ctz(bits);
                int rest = mask ^ (1 << i);
                int a = !rest, b = !rest;
                for (int neighbors = rest & out[i]; neighbors; neighbors &= neighbors-1)
                    a += start[rest][__builtin_ctz(neighbors)];
                for (int neighbors = rest & ~out[i]; neighbors; neighbors &= neighbors-1)
                    b += finish[rest][__builtin_ctz(neighbors)];
                start[mask][i] = a;
                finish[mask][i] = b;
                count[mask] += a;
            }
        }
        for (int i = 0; i < order; ++i) {
            rooted[i] = 0;
            int available = full ^ (1 << i);
            for (int before = available;; before = (before-1) & available) {
                rooted[i] += count[before] * start[full ^ before][i];
                if (!before) break;
            }
        }
    }

    int adjacent(int i, int j) const {
        int total = 0;
        int available = full ^ (1 << i) ^ (1 << j);
        for (int rest = available;; rest = (rest-1) & available) {
            int side = rest | (1 << i), other = full ^ side;
            total += finish[side][i] * start[other][j];
            total += start[side][i] * finish[other][j];
            if (!rest) break;
        }
        return total;
    }
};
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    int n = std::atoi(argv[1]);
    if (n < 1 || n > max_order) return 2;
    Profile profile(n);
    std::string word;
    int classes = 0;
    while (std::cin >> word) {
        if (static_cast<int>(word.size()) != n*(n-1)/2 ||
                word.find_first_not_of("01") != std::string::npos) return 1;
        profile.read(word);
        ++classes;
        for (int i = 0; i < n; ++i) {
            for (int j = i+1; j < n; ++j) {
                int slope = profile.rooted[i] + profile.rooted[j];
                int odd = slope >> __builtin_ctz(slope);
                if (odd != 17 && odd != 119) continue;
                int intercept = profile.count[profile.full] - profile.adjacent(i, j);
                int m = odd/17;
                if (intercept % m) continue;
                int a = intercept/m;
                if (a < 41 || a > 55 || !(a & 1)) continue;
                std::cout << n << ' ' << a << ' ' << m << ' ' << slope << ' '
                          << i << ' ' << j << ' ' << word << '\n';
            }
        }
    }
    std::cerr << classes << '\n';
}
