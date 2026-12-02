// Exhaustive p+1-speed exceptional covers at denominator p^2.
// c++ -std=c++17 -O3 -march=native square_replay.cpp -o /tmp/square_clock
// /tmp/square_clock all    (historical census through 61)
// /tmp/square_clock 67 71  (additional explicit primes)
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

using Word = std::uint64_t;

template <int Width>
struct SpeedSet {
    std::array<Word, Width> words{};

    void insert(int index) { words[index / 64] |= Word(1) << (index % 64); }
    void erase(int index) { words[index / 64] &= ~(Word(1) << (index % 64)); }

    void remove(const SpeedSet& other) {
        for (int i = 0; i < Width; ++i) words[i] &= ~other.words[i];
    }

    int common_count(const SpeedSet& other) const {
        int count = 0;
        for (int i = 0; i < Width; ++i)
            count += __builtin_popcountll(words[i] & other.words[i]);
        return count;
    }

    void assign_intersection(const SpeedSet& left, const SpeedSet& right) {
        for (int i = 0; i < Width; ++i) words[i] = left.words[i] & right.words[i];
    }
};

template <int P>
class CoverSearch {
    static constexpr int Parents = (P - 1) / 2;
    static constexpr int Size = P * Parents;
    static constexpr int N = P * P;
    static_assert(P < 128 && Parents <= 64, "digit and parent masks exceed capacity");
    using Digits = std::conditional_t<(P < 64), Word, unsigned __int128>;
    static constexpr Digits AllDigits = (Digits(1) << P) - 1;
    using Set = SpeedSet<(Size + 63) / 64>;

    std::array<int, Size> units{}, parent{};
    std::array<std::array<unsigned char, Parents>, Size> digit{};
    std::array<Set, Size> incident{};
    std::array<int, Parents> selected_from{};
    std::array<Digits, Parents> occupied{};
    std::vector<int> chosen;
    std::uint64_t nodes = 0;

    static int folded(int residue, int modulus) {
        residue %= modulus;
        return std::min(residue, modulus - residue);
    }

    // Called only for nonempty masks. The second word uses physical digits 64..P-1.
    static int first_digit(Digits mask) {
        const Word low = static_cast<Word>(mask);
        if constexpr (P >= 64) {
            if (!low) return 64 + __builtin_ctzll(static_cast<Word>(mask >> 64));
        }
        return __builtin_ctzll(low);
    }

    bool search(Set candidates, Word sealed) {
        ++nodes;
        if (chosen.size() == P + 1) {
            return std::all_of(occupied.begin(), occupied.end(),
                               [](Digits occupied_here) { return occupied_here == AllDigits; });
        }

        Set options;
        int best = Parents + 1;
        for (int f = 0; f < Parents; ++f) {
            for (Digits holes = AllDigits ^ occupied[f]; holes; holes &= holes - 1) {
                const int d = first_digit(holes);
                const Set& hitting = incident[f * P + d];
                const int count = candidates.common_count(hitting);
                if (!count) return false;
                if (count < best) {
                    best = count;
                    options.assign_intersection(candidates, hitting);
                }
            }
        }
        // A smaller cover would already contain a full parent, disallowed below.
        if (best > Parents) return false;

        for (int word = 0; word < int(options.words.size()); ++word) {
            for (Word bits = options.words[word]; bits; bits &= bits - 1) {
                const int speed = 64 * word + __builtin_ctzll(bits);
                // In later branches all earlier choices for this hole are absent.
                candidates.erase(speed);
                const int source = parent[speed];
                if (selected_from[source] + 1 == P) continue;
                Set next = candidates;
                const auto previous = occupied;
                Word next_sealed = sealed;
                for (int f = 0; f < Parents; ++f) {
                    const int d = digit[speed][f];
                    const Digits mark = Digits(1) << d;
                    if ((sealed >> f) & 1) {
                        // Every previously occupied point here is already forbidden.
                        if (occupied[f] & mark) throw std::logic_error("sealed fiber hit twice");
                        next.remove(incident[f * P + d]);
                    } else if (occupied[f] & mark) {
                        // This is the sole double. Every further hit must be fresh.
                        next_sealed |= Word(1) << f;
                        for (Digits used = occupied[f]; used; used &= used - 1)
                            next.remove(incident[f * P + first_digit(used)]);
                    }
                    occupied[f] |= mark;
                }
                ++selected_from[source];
                chosen.push_back(speed);
                if (search(next, next_sealed)) return true;
                chosen.pop_back();
                --selected_from[source];
                occupied = previous;
            }
        }
        return false;
    }

public:
    CoverSearch() {
        std::array<std::vector<int>, Parents> times;
        int index = 0;
        for (int x = 1; x <= N / 2; ++x) {
            if (x % P == 0) continue;
            const int f = folded(x, P) - 1;
            times[f].push_back(x);
            units[index] = x;
            parent[index++] = f;
        }
        if (index != Size) throw std::logic_error("incorrect unit universe");
        for (int i = 0; i < Size; ++i) {
            for (int f = 0; f < Parents; ++f) {
                int hits = 0;
                for (int d = 0; d < P; ++d) {
                    if (folded(units[i] * times[f][d], N) > Parents) continue;
                    digit[i][f] = static_cast<unsigned char>(d);
                    incident[f * P + d].insert(i);
                    ++hits;
                }
                if (hits != 1) throw std::logic_error("mask is not a section");
            }
        }
    }

    void run() {
        Set candidates;
        for (int i = 1; i < Size; ++i) candidates.insert(i);
        // At most (p-1)/2 overlap edges on p+1 vertices leave an isolated
        // selected mask. Normalize it to 1 and exclude all its neighbors.
        for (int f = 0; f < Parents; ++f) {
            occupied[f] = Digits(1) << digit[0][f];
            candidates.remove(incident[f * P + digit[0][f]]);
        }
        chosen = {0};
        selected_from[0] = 1;
        const bool found = search(candidates, 0);
        std::cout << "p=" << P << " nodes=" << nodes << " exceptional=" << found;
        if (found) {
            for (int index : chosen) std::cout << ' ' << units[index];
        }
        std::cout << std::endl;
    }
};

const std::vector<int> historical_primes{5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61};

template <int P, int... Others>
void dispatch(int requested) {
    if (P == requested) {
        CoverSearch<P>().run();
    } else if constexpr (sizeof...(Others) > 0) {
        dispatch<Others...>(requested);
    } else {
        throw std::invalid_argument("supported primes are 5 through 71");
    }
}

int main(int argc, char** argv) {
    std::vector<int> selected;
    if (argc == 2 && std::string(argv[1]) == "all") {
        selected = historical_primes;
    } else {
        for (int i = 1; i < argc; ++i) selected.push_back(std::stoi(argv[i]));
        if (selected.empty()) selected = {5, 7, 11, 13, 17, 19, 23};
    }
    for (int p : selected)
        dispatch<5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71>(p);
}
