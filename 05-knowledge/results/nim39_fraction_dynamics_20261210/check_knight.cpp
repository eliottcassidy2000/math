// Exhaust all sums of two adjacent invisible intervals on a closed knight tour.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using Mask = std::uint64_t;
constexpr Mask bit(int i) { return Mask(1) << i; }
constexpr Mask color = 0xaa55aa55aa55aa55ULL;
constexpr Mask file = 0x0101010101010101ULL;
std::array<Mask, 64> neighbors{};
std::array<Mask, 25> generators{};
std::array<Mask, 46> lines{};
Mask transform_row[8][8][256]{};

void require(bool ok) {
    if (!ok) throw std::runtime_error("replay check failed");
}

int take(Mask &s) {
    int i = std::countr_zero(s);
    s &= s - 1;
    return i;
}

std::array<Mask, 8> jumps(Mask s) {
    constexpr Mask remove_left = ~(file | (file << 1));
    constexpr Mask remove_right = ~((file << 6) | (file << 7));
    return {(s & remove_left) << 6, (s & remove_right) << 10,
            (s & ~file) << 15, (s & ~(file << 7)) << 17,
            (s & remove_left) >> 10, (s & remove_right) >> 6,
            (s & ~file) >> 17, (s & ~(file << 7)) >> 15};
}

Mask neighborhood(Mask s) {
    Mask result = 0;
    for (Mask d : jumps(s)) result |= d;
    return result;
}

template<class Rows> int rank(const Rows &rows) {
    std::array<Mask, 64> pivot{};
    int count = 0;
    for (Mask row : rows) {
        while (row) {
            int j = std::countr_zero(row);
            if (!pivot[j]) {
                pivot[j] = row;
                ++count;
                break;
            }
            row ^= pivot[j];
        }
    }
    return count;
}

bool ghost(Mask s) {
    for (auto line : lines) if (std::popcount(s & line) % 2) return false;
    return true;
}

void initialize() {
    for (int u = 0; u < 64; ++u) {
        int r = u / 8, c = u % 8;
        for (int j : {r, 8 + c, 16 + r + c, 38 + r - c}) lines[j] |= bit(u);
        for (int v = 0; v < 64; ++v) {
            if (std::abs(r - v / 8) * std::abs(c - v % 8) == 2)
                neighbors[u] |= bit(v);
        }
        require(neighborhood(bit(u)) == neighbors[u]);
    }
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 5; ++j) {
        for (int v : {26, 19, 25, 16, 11, 2, 8, 1})
            generators[5 * i + j] |= bit(8 * i + j + v);
    }
    require(rank(lines) == 39 && rank(generators) == 25);
    for (auto g : generators) require(ghost(g));

    for (int t = 0; t < 8; ++t) for (int r = 0; r < 8; ++r) {
        for (int row = 0; row < 256; ++row) for (int c = 0; c < 8; ++c) {
            if (!(row & (1 << c))) continue;
            int i = (t & 1) ? c : r, j = (t & 1) ? r : c;
            if (t & 2) i = 7 - i;
            if (t & 4) j = 7 - j;
            transform_row[t][r][row] |= bit(8 * i + j);
        }
    }
}

bool canonical(Mask s) {
    for (int t = 1; t < 8; ++t) {
        Mask z = s, transformed = 0;
        for (int r = 0; r < 8; ++r, z >>= 8) transformed |= transform_row[t][r][z & 255];
        if (transformed < s) return false;
    }
    return true;
}

// Necessary conditions for a balanced, nontrivial Hamilton path.
bool path_candidate(Mask s, Mask &leaves) {
    if (!s || 2 * std::popcount(s & color) != std::popcount(s)) return false;
    Mask once = 0, twice = 0;
    for (Mask d : jumps(s)) {
        twice |= once & d;
        once |= d;
    }
    if (s & ~once) return false;
    leaves = s & ~twice;
    int count = std::popcount(leaves);
    if (count > 2 || (count == 2 && std::popcount(leaves & color) != 1)) return false;
    Mask seen = s & -s;
    while (seen != s) {
        Mask more = seen | (s & neighborhood(seen));
        if (more == seen) return false;
        seen = more;
    }
    return true;
}

// Eliminate forbidden-square projections, carrying each entire ghost as its lift.
std::vector<Mask> supported_basis(Mask allowed) {
    std::array<Mask, 64> pivot{};
    std::vector<Mask> kernel;
    for (Mask row : generators) {
        while (row & ~allowed) {
            int j = std::countr_zero(row & ~allowed);
            if (!pivot[j]) {
                pivot[j] = row;
                row = 0;
                break;
            }
            row ^= pivot[j];
        }
        if (row) kernel.push_back(row);
    }
    return kernel;
}

bool can_finish(int v, Mask remaining) {
    if (!remaining) return true;
    Mask opts = remaining & neighbors[v];
    while (opts) {
        int y = take(opts);
        if (can_finish(y, remaining ^ bit(y))) return true;
    }
    return false;
}

Mask endpoints(Mask s) {
    Mask ends = 0;
    for (Mask starts = s; starts;) {
        int x = take(starts);
        if (can_finish(x, s ^ bit(x))) ends |= bit(x);
    }
    return ends;
}

void verify_upper_bound() {
    const std::array<int, 64> tour = {
        0,10,16,1,18,35,20,5,11,26,36,30,15,21,6,23,29,12,2,8,25,40,
        57,42,27,33,48,58,52,37,43,28,45,62,47,53,63,46,31,14,4,19,
        9,3,13,7,22,39,54,60,50,56,41,24,34,51,61,55,38,44,59,49,32,17};
    Mask covered = 0, segment = 0;
    for (int i = 0; i < 64; ++i) {
        covered |= bit(tour[i]);
        require(neighbors[tour[i]] & bit(tour[(i+1) % 64]));
        if (4 <= i && i < 16) segment |= bit(tour[i]);
    }
    require(covered == ~Mask(0) && ghost(segment) && !(segment & bit(0)));
}

int main() {
    initialize();
    verify_upper_bound();
    int unions = 0, dimension_two = 0, splits = 0, no_path = 0, no_bridge = 0, trapped = 0;
    Mask u = 0;
    for (unsigned k = 1; k < (1u << 25); ++k) {
        u ^= generators[std::countr_zero(k)];
        Mask leaves_c = 0, unused = 0;
        if (!path_candidate(~u, leaves_c) || !path_candidate(u, unused) || !canonical(u)) continue;
        ++unions;
        auto basis = supported_basis(u);
        if (basis.size() < 2) continue;
        ++dimension_two;
        Mask a = 0;
        for (unsigned j = 1; j < (1u << basis.size()); ++j) {
            a ^= basis[std::countr_zero(j)];
            Mask b = u ^ a;
            if (a >= b || !path_candidate(a, unused) || !path_candidate(b, unused)) continue;
            ++splits;
            require(ghost(a) && ghost(b) && !(a & b));
            Mask ea = endpoints(a), eb = endpoints(b);
            std::cout << std::hex << std::setfill('0') << std::setw(16) << a << " "
                      << std::setw(16) << b << std::dec << "  ";
            if (!ea || !eb) {
                ++no_path;
                std::cout << "no spanning path on a ghost";
            } else if (!(neighborhood(ea) & eb)) {
                ++no_bridge;
                std::cout << "no knight edge between feasible ghost endpoints";
            } else if (leaves_c & ~neighborhood(ea | eb)) {
                ++trapped;
                std::cout << "forced complement endpoint cannot join either ghost";
            } else {
                throw std::runtime_error("unresolved three-interval candidate");
            }
            std::cout << "\n";
        }
    }
    require(unions == 116 && dimension_two == 77 && splits == 5);
    require(no_path == 1 && no_bridge == 3 && trapped == 1);
    std::cout << "116 unions, 77 kernels of dimension >=2, 5 splits, 0 feasible; "
              << "63-probe closed-tour witness checked\n";
}
