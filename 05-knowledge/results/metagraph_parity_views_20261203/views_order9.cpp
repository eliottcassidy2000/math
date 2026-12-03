// Input is gentourng's nine-vertex 36-bit upper triangle, one representative per line.
// Output: path count, 16 reflection-summed coordinates, and two exact star statistics.
#include <array>
#include <cstdint>
#include <iostream>
#include <string>

constexpr int n = 9;
constexpr int full = (1 << n) - 1;
std::array<int, n> rows, path;
std::array<std::array<unsigned, 256>, 4> byte_histogram;

// Each entry selects the visible bits of one byte of the full tiling. Both the
// literal and reflected view are accumulated at each of the middle two probes.
std::uint8_t selectors[2][2][4][256] = {};
std::uint32_t weights[2][128] = {};
std::uint64_t sums[2] = {};

std::uint64_t weight(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return (x ^ (x >> 31)) % 10000019;
}

void initialize_stars(const int (&slot)[n][n]) {
    for (int probe = 0; probe < 2; ++probe) {
        int v = probe + 2, pos = 0;
        for (int w = 0; w < n; ++w) {
            if (w >= v-1 && w <= v+1) continue;
            int i = w < v ? w : v, j = w < v ? v : w;
            int coords[2] = {slot[i][j],slot[n-1-j][n-1-i]};
            for (int side = 0; side < 2; ++side) {
                int k = coords[side];
                for (int byte = 0; byte < 256; ++byte) {
                    if ((byte >> (k%8)) & 1) selectors[probe][side][k/8][byte] |= 1 << pos;
                }
            }
            ++pos;
        }
        for (int x = 0; x < (1 << pos); ++x) weights[probe][x] = weight(991*v + x);
    }
}

void record_stars(unsigned mask) {
    for (int probe = 0; probe < 2; ++probe) for (int side = 0; side < 2; ++side) {
        int pattern = 0;
        for (int b = 0; b < 4; ++b) pattern |= selectors[probe][side][b][(mask >> (8*b)) & 255u];
        sums[probe] += weights[probe][pattern];
    }
}

template<int depth>
void visit(int remaining, unsigned mask) {
    int choices = remaining;
    if constexpr (depth != 0) choices &= rows[path[depth - 1]];
    while (choices) {
        int u = __builtin_ctz(static_cast<unsigned>(choices));
        choices &= choices - 1;
        unsigned added = 0;
        for (int p = 0; p < depth - 1; ++p) {
            added |= ((rows[path[p]] >> u) & 1u) << p;
        }
        // Tiles are packed by right endpoint, then by left endpoint.
        auto next = mask | (added << ((depth - 1) * (depth - 2) / 2));
        if constexpr (depth + 1 == n) {
            record_stars(next);
            for (int b = 0; b < 4; ++b) ++byte_histogram[b][(next >> (8*b)) & 255u];
        } else {
            path[depth] = u;
            visit<depth + 1>(remaining ^ (1 << u), next);
        }
    }
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int slot[n][n] = {}, position = 0;
    for (int j = 2; j < n; ++j)
        for (int i = 0; i < j-1; ++i) slot[i][j] = position++;
    initialize_stars(slot);
    std::string graph;
    while (std::getline(std::cin, graph)) {
        if (graph.size() != 36 || graph.find_first_not_of("01") != std::string::npos) return 2;
        rows = {};
        sums[0] = sums[1] = 0;
        byte_histogram = {};
        int p = 0;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            if (graph[p++] == '1') rows[i] |= 1 << j;
            else rows[j] |= 1 << i;
        }
        visit<0>(full, 0);
        std::array<std::uint32_t, 28> counts{};
        std::array<std::uint64_t, 19> output{};
        for (int b = 0; b < 4; ++b) for (int v = 0; v < (b == 3 ? 16 : 256); ++v) {
            auto multiplicity = byte_histogram[b][v];
            if (b == 0) output[0] += multiplicity;
            for (unsigned a = v; a; a &= a-1) counts[8*b + __builtin_ctz(a)] += multiplicity;
        }
        p = 1;
        for (int i = 0; i < n; ++i) for (int j = i+2; j < n; ++j) if (i+j <= n-1) {
            output[p++] = counts[slot[i][j]] + counts[slot[n-1-j][n-1-i]];
        }
        output[17] = sums[0];
        output[18] = sums[1];
        std::cout.write(reinterpret_cast<const char*>(output.data()), sizeof(output));
    }
}
