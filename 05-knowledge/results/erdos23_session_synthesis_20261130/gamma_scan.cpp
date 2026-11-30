// Compile with c++ -O3 -std=c++17 gamma_scan.cpp -o /tmp/gamma_scan.
// For one order use geng -q -ct 11 | /tmp/gamma_scan 11.
// Input is headerless short graph6. The caller supplies the connected,
// triangle-free catalogue. Every maximum cut is counted once up to reversal.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Mask = unsigned;
constexpr int max_order = 16;
using Adjacency = std::array<Mask, max_order>;

int first_vertex(Mask nonempty) { return __builtin_ctz(nonempty); }
int size_of(Mask set) { return __builtin_popcount(set); }
Mask vertex(int i) { return 1U << i; }

Adjacency decode(const std::string& line, int n) {
    const int pairs = n * (n - 1) / 2;
    if (line.size() != static_cast<std::size_t>(1 + (pairs + 5) / 6) ||
        static_cast<int>(line[0]) - 63 != n) {
        throw std::runtime_error("unexpected graph6 order or length");
    }
    for (char c : line) {
        if (c < 63 || c > 126) throw std::runtime_error("invalid graph6 byte");
    }
    Adjacency adjacent{};
    int bit = 0;
    for (int j = 1; j < n; ++j) {
        for (int i = 0; i < j; ++i, ++bit) {
            const int chunk = line[1 + bit / 6] - 63;
            if (chunk & (1 << (5 - bit % 6))) {
                adjacent[i] |= vertex(j);
                adjacent[j] |= vertex(i);
            }
        }
    }
    return adjacent;
}

int gamma_value(const Adjacency& adjacent, Mask side, int n) {
    // For each deleted edge ij, price its shortest detour in the kept graph
    // by (distance+1)^2. Count the edge only from its lower-numbered end.
    Adjacency kept{};
    for (int i = 0; i < n; ++i) {
        kept[i] = adjacent[i] & ((side & vertex(i)) ? ~side : side);
    }
    int gamma = 0;
    for (int i = 0; i < n; ++i) {
        Mask pending = (adjacent[i] ^ kept[i]) & ~(vertex(i + 1) - 1);
        Mask frontier = vertex(i), seen = frontier;
        int distance = 0;
        while (pending) {
            Mask next = 0;
            for (Mask work = frontier; work; work &= work - 1) {
                next |= kept[first_vertex(work)];
            }
            frontier = next & ~seen;
            if (!frontier) throw std::runtime_error("no crossing detour");
            seen |= frontier;
            ++distance;
            gamma += size_of(pending & frontier) * (distance + 1) * (distance + 1);
            pending &= ~frontier;
        }
    }
    return gamma;
}

int main(int argc, char** argv) {
    if (argc != 2) { std::cerr << "usage: gamma_scan order < graph6\n"; return 2; }
    const int n = std::stoi(argv[1]);
    if (n < 2 || n > max_order) return 2;
    const Mask cut_count = vertex(n - 1);  // Last vertex fixed on side zero.
    std::vector<int> crossing(cut_count);
    std::vector<Mask> optimal;
    std::uint64_t graphs = 0, cuts = 0, equality_graphs = 0, equality_cuts = 0;
    std::uint64_t bipartite = 0, failed_graphs = 0, failed_cuts = 0;
    int largest_gamma = 0;
    for (std::string graph6; std::cin >> graph6;) {
        const auto adjacent = decode(graph6, n);
        std::array<int, max_order> degree{};
        int degree_sum = 0;
        for (int v = 0; v < n; ++v) {
            degree[v] = size_of(adjacent[v]);
            degree_sum += degree[v];
        }
        int best = 0;
        optimal.assign(1, 0);
        for (Mask side = 1; side < cut_count; ++side) {
            const Mask old = side & (side - 1);
            const int v = first_vertex(side);
            crossing[side] = crossing[old] + degree[v] - 2 * size_of(old & adjacent[v]);
            if (crossing[side] < best) continue;
            if (crossing[side] > best) { optimal.clear(); best = crossing[side]; }
            optimal.push_back(side);
        }
        ++graphs;
        cuts += optimal.size();
        if (2 * best == degree_sum) { ++bipartite; continue; }
        bool equal = false, failed = false;
        for (Mask side : optimal) {
            const int gamma = gamma_value(adjacent, side, n);
            largest_gamma = std::max(largest_gamma, gamma);
            if (gamma == n*n) { equal = true; ++equality_cuts; }
            if (gamma > n*n) {
                if (!failed_cuts) std::cerr << "first violation: " << graph6
                    << " cut " << side << " gamma " << gamma << "\n";
                failed = true; ++failed_cuts;
            }
        }
        equality_graphs += equal;
        failed_graphs += failed;
    }
    if (!graphs) return 2;
    std::cout << n << " " << graphs << " " << bipartite << " " << cuts
        << " " << equality_graphs << " " << equality_cuts << " " << largest_gamma
        << " " << failed_graphs << " " << failed_cuts << "\n";
    return failed_graphs ? 1 : 0;
}
