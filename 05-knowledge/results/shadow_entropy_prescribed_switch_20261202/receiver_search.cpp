// Read one order of nauty gentourng -q output. Search for a prescribed
// lower height and right marked start count using the fixed six-site donor.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using Count = std::int64_t;
using Table = std::vector<std::vector<Count>>;

static Table path_ends(const std::vector<int>& incoming) {
    int n = incoming.size(), full = (1 << n) - 1;
    Table dp(full + 1, std::vector<Count>(n));
    for (int mask = 1; mask <= full; ++mask) {
        for (int sites = mask; sites; sites &= sites - 1) {
            int j = __builtin_ctz(sites), rest = mask ^ (1 << j);
            if (!rest) dp[mask][j] = 1;
            for (int choices = rest & incoming[j]; choices; choices &= choices - 1)
                dp[mask][j] += dp[rest][__builtin_ctz(choices)];
        }
    }
    return dp;
}

static Count inversions(Count y) {
    Count total = 0;
    while (y) {
        Count prefix = y / 2;
        if (y % 2 == 0) total += prefix + prefix % 2;
        y = prefix;
    }
    return total;
}

static bool strong_seed(const std::vector<int>& out, int q) {
    // The seed has the apex as its last vertex. Check both reachability directions.
    int n = out.size(), full = (1 << (n+1)) - 1;
    std::vector<int> rows = out;
    for (int i = 0; i < n; ++i) if (!(q & (1<<i))) rows[i] |= 1<<n;
    rows.push_back(q);
    for (int reverse = 0; reverse < 2; ++reverse) {
        int seen = 1<<n, todo = seen;
        while (todo) {
            int k = __builtin_ctz(todo);
            todo &= todo-1;
            int fresh = rows[k] & ~seen;
            todo |= fresh;
            seen |= fresh;
        }
        if (seen != full) return false;
        for (int i = 0; i <= n; ++i) rows[i] ^= full ^ (1<<i);
    }
    return true;
}

static bool search(const std::vector<int>& out, Count target, int wanted_start) {
    int n = out.size(), full = (1 << n) - 1;
    std::vector<int> in(n);
    for (int i = 0; i < n; ++i) in[i] = full ^ (1 << i) ^ out[i];
    auto ends = path_ends(in), starts = path_ends(out);
    std::vector<int> candidates;
    std::vector<Count> subset_starts(full + 1);
    for (int mask = 1; mask <= full; ++mask) {
        subset_starts[mask] = subset_starts[mask & (mask - 1)]
                            + starts[full][__builtin_ctz(mask)];
        if (subset_starts[mask] == wanted_start) candidates.push_back(mask);
    }
    if (candidates.empty()) return false;

    std::vector<Count> h(full + 1);
    h[0] = 1;
    for (int mask = 1; mask <= full; ++mask)
        for (Count value : ends[mask]) h[mask] += value;
    std::vector<Count> start_response(n), end_response(n);
    Table boundary(n, std::vector<Count>(n));
    Count z = 0;
    for (int mask = 0; mask <= full; ++mask) {
        int rest = full ^ mask;
        z += h[mask] * h[rest];
        for (int sites = mask; sites; sites &= sites - 1) {
            int i = __builtin_ctz(sites);
            start_response[i] += starts[mask][i] * h[rest];
            end_response[i] += ends[mask][i] * h[rest];
            for (int other = rest; other; other &= other - 1) {
                int j = __builtin_ctz(other);
                boundary[i][j] += ends[mask][i] * starts[rest][j];
            }
        }
    }
    for (int q : candidates) {
        Count h_seed = wanted_start, r_seed = h[full], a = 0, e = 0;
        for (int i = 0; i < n; ++i) {
            if (q & (1 << i)) {
                a += start_response[i];
                continue;
            }
            e += ends[full][i];
            r_seed += end_response[i];
            for (int other = q; other; other &= other - 1)
                h_seed += boundary[i][__builtin_ctz(other)];
        }
        h_seed += e;
        Count base = 23*h_seed + 24*r_seed - 10*wanted_start;
        Count linear = 23*a + 24*z, alpha = 23*h[full], gamma = 23*(h[full] - e);
        // F(y) lies in [0,y]. A bare receiver must already be strong.
        Count ymin = std::max<Count>(0,(target - base - gamma + linear + alpha - 1)/(linear + alpha));
        for (Count y = ymin; y <= (target - base)/linear; ++y) {
            if (base + linear*y + alpha*inversions(y) + gamma*(y % 2) != target) continue;
            if (y == 0 && !strong_seed(out, q)) continue;
            std::cout << "target " << target << " starts " << wanted_start << " word " << y << " seed";
            for (int i = 0; i < n; ++i)
                std::cout << ' ' << (out[i] | ((q & (1<<i)) ? 0 : 1<<n));
            std::cout << ' ' << q << " polynomial " << base << ' ' << linear
                      << ' ' << alpha << ' ' << gamma << '\n';
            return true;
        }
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 3) { std::cerr << "usage: receiver_search target right-start < nauty-tournaments\n"; return 2; }
    Count target = std::stoll(argv[1]);
    int wanted = std::stoi(argv[2]);
    if (target < 1 || target > 1000000000 || wanted < 1) return 2;
    std::string bits;
    long count = 0;
    while (std::cin >> bits) {
        int n = 1;
        while (n*(n-1)/2 < static_cast<int>(bits.size())) ++n;
        if (n*(n-1)/2 != static_cast<int>(bits.size()) || n > 12 ||
            bits.find_first_not_of("01") != std::string::npos) return 2;
        std::vector<int> out(n);
        int k = 0;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j)
            if (bits[k++] == '0') out[j] |= 1<<i; else out[i] |= 1<<j;
        ++count;
        if (search(out, target, wanted)) { std::cout << "examined " << count << '\n'; return 0; }
    }
    std::cout << "exhausted " << count << " input boards\n";
    return 0;
}
