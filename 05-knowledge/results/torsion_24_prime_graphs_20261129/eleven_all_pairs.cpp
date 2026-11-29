// c++ -O3 -std=c++17 eleven_all_pairs.cpp -o /tmp/eleven_all_pairs
// /tmp/eleven_all_pairs
#include <array>
#include <cstdint>
#include <iostream>
#include <utility>
#include <vector>

using Rows = std::array<int, 7>;
using Profile = std::array<std::array<int, 7>, 7>;
using Word = std::uint64_t;
constexpr int modulus = 91;
constexpr int period = 12;
constexpr int max_length = 120;
constexpr int full = (1 << 7) - 1;

struct Runs {
    std::array<std::array<Word, 7>, max_length + 1> wrap{};
    std::array<std::array<int, 7>, max_length + 1> small{};

    Runs() {
        wrap[0][0] = small[0][0] = 1;
        for (int m = 1; m <= max_length; ++m) {
            for (int k = 1; k <= 6; ++k) {
                // k! S(m,k) = k(k! S(m-1,k) + (k-1)! S(m-1,k-1)).
                wrap[m][k] = k * (wrap[m-1][k] + wrap[m-1][k-1]);
                small[m][k] = k * (small[m-1][k] + small[m-1][k-1]) % modulus;
                if (m > period && small[m][k] != small[m-period][k]) {
                    throw "invalid sieve period";
                }
            }
        }
    }
};

void paths(const Rows& arcs, int last, int pending, int u, int v,
           int nu, int nv, Profile& counts) {
    if (!pending && nu && nv) {
        ++counts[nu][nv];
    }
    const int available = pending | (1 << u) | (1 << v);
    int choices = (last < 0 ? full : arcs[last]) & available;
    while (choices) {
        const int bit = choices & -choices;
        choices -= bit;
        const int next = __builtin_ctz(static_cast<unsigned>(bit));
        paths(arcs, next, pending & ~bit, u, v,
              nu + (next == u), nv + (next == v), counts);
    }
}

Profile profile(const Rows& arcs, int u, int v) {
    Profile counts{};
    paths(arcs, -1, full ^ (1 << u) ^ (1 << v), u, v, 0, 0, counts);
    if (!counts[2][1] || !counts[1][2]) {
        throw "the directed seven-cycle should give both two-run words";
    }
    return counts;
}

template<class Number>
std::array<Number, 7> project(const Profile& counts, const std::array<Number, 7>& row) {
    std::array<Number, 7> result{};
    for (int j = 1; j <= 6; ++j) {
        for (int i = 1; i <= 6; ++i) {
            result[j] += counts[i][j] * row[i];
        }
    }
    return result;
}

template<class Number>
Number evaluate(const std::array<Number, 7>& row, const std::array<Number, 7>& column) {
    Number result{};
    for (int j = 1; j <= 6; ++j) {
        result += row[j] * column[j];
    }
    return result;
}

struct Target {
    int exponent;
    int bound;
    int small;
    Word wrap;
    long long survivors = 0;
    long long low_sieve = 0;

    explicit Target(int p) : exponent(p), bound(2*p-2) {
        int two_p = 1;
        for (int i = 0; i < p; ++i) {
            two_p = 2 * two_p % modulus;
        }
        int previous = (two_p * 46) % modulus;  // 2 inverse modulo 91
        small = (previous * (two_p - 1)) % modulus;
        wrap = (Word(1) << (p-1)) * ((Word(1) << p) - 1);
    }
};

int main() {
    const std::array<int, 7> labels{2, 3, 4, 5, 7, 11, 13};
    // Indices refer to the ascending integer labels above. The three routes
    // are 4->5, 4->7->3->5 and 5->2->13->11->4.
    const std::array<std::pair<int,int>, 8> fixed{{
        {2,3}, {2,4}, {4,1}, {1,3}, {3,0}, {0,6}, {6,5}, {5,2}
    }};
    Rows base{};
    for (auto [i,j] : fixed) base[i] |= 1 << j;
    std::vector<std::pair<int,int>> free;
    for (int i = 0; i < 7; ++i) {
        for (int j = i+1; j < 7; ++j) {
            if (!(base[i] & (1 << j)) && !(base[j] & (1 << i))) free.emplace_back(i,j);
        }
    }
    const Runs runs;
    std::vector<Target> targets;
    for (int p : {3,5,7,13,17,19,31,61}) targets.emplace_back(p);
    long long number = 0;
    for (int mask = 0; mask < (1 << free.size()); ++mask) {
        Rows arcs = base;
        for (size_t k = 0; k < free.size(); ++k) {
            auto [i,j] = free[k];
            if (mask & (1 << k)) std::swap(i,j);
            arcs[i] |= 1 << j;
        }
        Rows flipped = arcs;
        flipped[2] ^= 1 << 3;
        flipped[3] ^= 1 << 2;
        for (int u : {0,1,4,5,6}) for (int v : {0,1,4,5,6}) {
            if (u >= v) continue;
            ++number;
            Profile a = profile(arcs, u, v), b = profile(flipped, u, v);
            std::array<std::array<Word,7>,max_length+1> rows_a{}, rows_b{};
            std::array<bool,max_length+1> ready{};
            for (int rm = 1; rm <= period; ++rm) {
                // With at most 120*4^6 collapsed words, the 91-residue
                // projection fits signed int. Reduce each component before
                // multiplying it by the column.
                auto ar = project(a, runs.small[rm]), br = project(b, runs.small[rm]);
                for (int j = 1; j <= 6; ++j) { ar[j] %= modulus; br[j] %= modulus; }
                for (int rn = 1; rn <= period; ++rn) {
                    int av = evaluate(ar,runs.small[rn]) % modulus;
                    int bv = evaluate(br,runs.small[rn]) % modulus;
                    if ((av + 2) % modulus != bv && (bv + 2) % modulus != av) continue;
                    for (auto& target : targets) {
                        if (rm > target.bound || rn > target.bound) continue;
                        const int lo = (target.small + modulus - 1) % modulus;
                        const int hi = (target.small + 1) % modulus;
                        if (!((av == lo && bv == hi) || (av == hi && bv == lo))) continue;
                        const Word aw = target.wrap + (av == lo ? Word(-1) : Word(1));
                        const Word bw = target.wrap + (av == lo ? Word(1) : Word(-1));
                        for (int m = rm; m <= target.bound; m += period) {
                            if (!ready[m]) {
                                rows_a[m] = project(a, runs.wrap[m]);
                                rows_b[m] = project(b, runs.wrap[m]);
                                ready[m] = true;
                            }
                            for (int n = rn; n <= target.bound; n += period) {
                                ++target.low_sieve;
                                if (evaluate(rows_a[m],runs.wrap[n]) == aw &&
                                    evaluate(rows_b[m],runs.wrap[n]) == bw) {
                                    // Both counts lie below 2^64 because order!
                                    // does for orders at most 20. All observed
                                    // survivors have order seven or nine.
                                    if (m + n + 5 > 20 || target.exponent > 31) {
                                        throw "an exact lift is required for this modular survivor";
                                    }
                                    if (!target.survivors) {
                                        std::cout << "first exact witness at exponent " << target.exponent
                                                  << ": mask " << mask << ", labels " << labels[u] << ' '
                                                  << labels[v] << ", sizes " << m << ' ' << n
                                                  << ", counts " << aw << ' ' << bw << '\n';
                                    }
                                    ++target.survivors;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    std::cout << "completion/receiver pairs " << number << '\n';
    if (number != 81920) throw "unexpected universe size";
    for (const auto& t : targets) {
        const int expected = t.exponent == 3 ? 20 : t.exponent == 5 ? 28 : 0;
        if (t.survivors != expected) throw "unexpected exact witness count";
        std::cout << "exponent " << t.exponent << ": mod 91 survivors " << t.low_sieve
                  << ", exact witnesses after mod 2^64 " << t.survivors << '\n';
    }
}
