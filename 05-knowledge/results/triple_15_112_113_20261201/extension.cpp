// Input: gentourng upper-triangle ASCII representatives for one fixed order.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::int64_t;
using Matrix = std::vector<std::vector<Count>>;

Matrix end_counts(const std::vector<int>& in) {
    int n = in.size();
    Matrix result(1 << n, std::vector<Count>(n));
    for (int v = 0; v < n; ++v) result[1 << v][v] = 1;
    for (int mask = 1; mask < (1 << n); ++mask) {
        if (std::has_single_bit(static_cast<unsigned>(mask))) continue;
        for (int vertices = mask; vertices; vertices &= vertices-1) {
            int v = std::countr_zero(static_cast<unsigned>(vertices));
            int rest = mask ^ (1 << v);
            for (int pred = rest & in[v]; pred; pred &= pred-1) {
                int u = std::countr_zero(static_cast<unsigned>(pred));
                result[mask][v] += result[rest][u];
            }
        }
    }
    return result;
}

Count module_endpoint(const Matrix& end) {
    std::vector<Count> h(end.size());
    h[0] = 1;
    for (size_t s = 1; s < end.size(); ++s)
        h[s] = std::accumulate(end[s].begin(), end[s].end(), Count(0));
    Count c = 0;
    size_t full = h.size() - 1;
    for (size_t s = 0; s <= full; ++s) c += h[s] * h[full ^ s];
    return 75 * c - 37 * h[full];
}

bool prime(Count value) {
    if (value < 2) return false;
    if (value % 2 == 0) return value == 2;
    for (Count d = 3; d <= value/d; d += 2)
        if (value % d == 0) return false;
    return true;
}

int main(int argc, char** argv) {
    bool modules = argc == 3 && std::string(argv[2]) == "--modules";
    if (argc != 2 && !modules) return 2;
    std::map<Count, std::string> endpoints;
    Count prime_modules = 0;
    int n = std::stoi(argv[1]);
    if (n < 1 || n > 12) return 2;
    int full = (1 << n) - 1;
    Count inputs = 0, parents = 0, hits = 0, hit_parents = 0, max_child = 0;
    for (std::string word; std::getline(std::cin, word);) {
        if (word.size() != static_cast<unsigned>(n*(n-1)/2)) return 3;
        std::vector<int> in(n), out(n);
        int k = 0;
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            char bit = word[k++];
            if (bit != '0' && bit != '1') return 3;
            int from = bit == '1' ? i : j, to = i + j - from;
            out[from] |= 1 << to;
            in[to] |= 1 << from;
        }
        ++inputs;
        auto end = end_counts(in);
        if (modules) {
            Count value = module_endpoint(end);
            if (prime(value)) {
                ++prime_modules;
                endpoints.try_emplace(value, word);
            }
            continue;
        }
        Count h = 0;
        for (Count x : end[full]) h += x;
        if (h != 113) continue;
        ++parents;
        auto start = end_counts(out);
        Matrix middle(n, std::vector<Count>(n));
        for (int left = 1; left < full; ++left) {
            int right = full ^ left;
            for (int u = 0; u < n; ++u) if (end[left][u]) {
                for (int v = 0; v < n; ++v) {
                    middle[u][v] += end[left][u] * start[right][v];
                }
            }
        }
        bool success = false;
        for (int mask = 0; mask <= full; ++mask) {
            Count child = 0;
            for (int u = 0; u < n; ++u) {
                if ((mask >> u) & 1) child += start[full][u];
                else {
                    child += end[full][u];
                    for (int v = 0; v < n; ++v) if ((mask >> v) & 1) child += middle[u][v];
                }
            }
            max_child = std::max(max_child,child);
            if (child == 791) {
                std::cout << "witness " << word << " apex mask " << mask << "\n";
                ++hits;
                success = true;
            }
        }
        if (success) ++hit_parents;
    }
    if (modules) {
        for (const auto& [value, word] : endpoints) {
            std::cout << "prime " << value << " " << n << " " << (word.empty() ? "-" : word) << "\n";
        }
        std::cout << "order " << n << ", modules " << inputs << ", prime modules "
                  << prime_modules << ", distinct prime endpoints " << endpoints.size() << "\n";
        return 0;
    }
    std::cout << "order " << n << ", inputs " << inputs << ", 113-parents " << parents
              << ", successful parents " << hit_parents << ", successful masks " << hits
              << ", maximum child " << max_child << "\n";
}
