// Read nauty gentourng's default upper triangular strings on standard input.
#include <algorithm>
#include <array>
#include <iostream>
#include <optional>
#include <set>
#include <string>

using Board = std::array<int, 10>;
int degree(int bits) { return __builtin_popcount(static_cast<unsigned>(bits)); }
int tetra(int i) { return (i - 1) * i * (i + 1) / 6; }

int paths(const Board& rows, int n) {
    // Forward extension from a singleton, indexed by the final vertex.
    int dp[1 << 10][10]{};
    const int full = (1 << n) - 1;
    for (int i = 0; i < n; ++i) dp[1 << i][i] = 1;
    for (int mask = 1; mask < full; ++mask) {
        for (int last = 0; last < n; ++last) {
            int count = dp[mask][last];
            if (!count) continue;
            for (int next = rows[last] & ~mask; next; next &= next - 1) {
                int bit = next & -next;
                dp[mask | bit][__builtin_ctz(static_cast<unsigned>(bit))] += count;
            }
        }
    }
    int count = 0;
    for (int i = 0; i < n; ++i) count += dp[full][i];
    return count;
}

bool arc(const Board& rows, int i, int j) { return (rows[i] >> j) & 1; }
void flip(Board& rows, int i, int j) {
    rows[i] ^= 1 << j;
    rows[j] ^= 1 << i;
}

struct Route {
    int donor, transit, receiver;
};

using Routes = std::array<Route, 2>;

std::optional<Routes> routes_to_target(const Board& rows, const Board& degrees,
                                       int n, int low, int pin, int target) {
    int highs = 0;
    for (int i = 0; i < n; ++i) {
        if (degrees[i] == degrees[low] + 2 && i != pin) highs |= 1 << i;
    }
    for (int first = 0; first < n; ++first) {
        if (!(highs & (1 << first))) continue;
        for (int second = 0; second < n; ++second) {
            if (first == second || !(highs & (1 << second))) continue;
            for (int gain = 0; gain < n; ++gain) {
                if (gain == first || gain == second || !(highs & (1 << gain))) continue;
                int marks = (1 << low) | (1 << gain) | (1 << first) | (1 << second);
                for (int u = 0; u < n; ++u) {
                    if ((marks & (1 << u)) || !arc(rows, first, u) || !arc(rows, u, low)) continue;
                    for (int v = 0; v < n; ++v) {
                        if (u == v || (marks & (1 << v)) ||
                            !arc(rows, second, v) || !arc(rows, v, gain)) continue;
                        Board after = rows;
                        flip(after, first, u);
                        flip(after, u, low);
                        flip(after, second, v);
                        flip(after, v, gain);
                        if (paths(after, n) == target) {
                            return Routes{{{first, u, low}, {second, v, gain}}};
                        }
                    }
                }
            }
        }
    }
    return {};
}

void search_board(const Board& rows, const std::string& word, int n,
                  bool padded, std::set<int>& found) {
    const static std::set<int> targets{137, 193, 233, 239, 377, 959, 1351, 1631, 1673};
    Board degrees{};
    for (int i = 0; i < n; ++i) degrees[i] = degree(rows[i]);
    int h = 0;
    for (int low = 0; low < n; ++low) {
        int x = degrees[low] + 1;
        if (std::count(degrees.begin(), degrees.begin() + n, x + 1) < 3) continue;
        if (!h) h = paths(rows, n);
        if (found.count(h) || (padded && !targets.count(h))) return;
        for (int tail = 0; tail == 0 || padded; ++tail) {
            int base = tetra(x + tail) + 3 * tetra(x + tail + 2);
            if (2 * base + 1 > h) break;
            int w = 1;
            while (2 * (base + tetra(w)) + 1 < h) ++w;
            if (2 * (base + tetra(w)) + 1 != h) continue;
            bool external = w == 1 || (padded && (w <= tail || w > n + tail));
            for (int pin = -1; pin < n; ++pin) {
                // A pin outside the core can be in the bottom or top chain.
                if (pin == low || (pin < 0 ? !external : degrees[pin] + 1 + tail != w)) continue;
                auto routes = routes_to_target(rows, degrees, n, low, pin, h+2);
                if (routes) {
                    std::cout << h << ' ' << n << ' ' << word;
                    for (const auto& route : *routes) {
                        std::cout << ' ' << route.donor << ' ' << route.transit << ' ' << route.receiver;
                    }
                    std::cout << ' ' << pin << ' ' << tail << ' ' << w << '\n';
                    found.insert(h);
                    return;
                }
            }
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 2 || argc > 3) return 1;
    bool padded = argc == 3;
    if (padded && std::string(argv[2]) != "padded") return 1;
    int n = std::stoi(argv[1]);
    if (n < 6 || n > 10) return 1;
    std::set<int> found;
    std::string word;
    int boards = 0;
    while (std::cin >> word) {
        if (static_cast<int>(word.size()) != n * (n - 1) / 2) return 1;
        Board rows{};
        int pos = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                char bit = word[pos++];
                if (bit == '1') rows[i] |= 1 << j;
                else if (bit == '0') rows[j] |= 1 << i;
                else return 1;
            }
        }
        ++boards;
        search_board(rows, word, n, padded, found);
    }
    std::cerr << "order " << n << ", classes " << boards << ", distinct rungs " << found.size() << '\n';
}
