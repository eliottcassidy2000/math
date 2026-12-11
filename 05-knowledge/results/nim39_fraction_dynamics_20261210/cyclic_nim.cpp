// Exact cyclic-additive to XOR energy and its first-bit squared defect for Q.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Counts {
    std::int64_t raw = 0;
    std::int64_t defect = 0;
};

Counts count_directions(const std::vector<int>& q) {
    const int n = static_cast<int>(q.size());
    Counts result;
    std::vector<int> first(n), triple(n);
    // D(d) = D(-d), and adding n/2 to d flips the top bit in both tables.
    for (int d = 0; d <= n/4; ++d) {
        const int orbit = (n == 2 || d == 0 || 4*d == n) ? 2 : 4;
        std::fill(first.begin(), first.end(), 0);
        std::fill(triple.begin(), triple.end(), 0);
        for (int x = 0; x < n/2; ++x) {
            ++first[q[x] ^ q[(x+d) & (n-1)]];
            ++triple[q[x] ^ q[(x+3*d) & (n-1)]];
        }
        for (int s = 0; s < n; ++s) {
            const std::int64_t a = 2*first[s], b = 2*triple[s];
            result.raw += orbit*a*a;
            result.defect += orbit*(a-b)*(a-b);
        }
    }
    return result;
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: cyclic-nim MAX_WIDTH (1..19)\n";
        return 1;
    }
    const int last = std::stoi(argv[1]);
    if (last < 1 || last > 19) return 1;
    std::vector<int> q{0};
    Counts prev;
    for (int h = 1; h <= last; ++h) {
        const int n = static_cast<int>(q.size());
        std::vector<int> next(2*n);
        for (int x = 0; x < n; ++x) {
            next[2*x] = 2*q[x];
            next[2*x+1] = 1 + 2*q[(3*x+2) & (n-1)];
        }
        q.swap(next);
        const auto counts = count_directions(q);
        if (h >= 2 && counts.raw != 6*prev.raw-2*prev.defect)
            throw std::logic_error("cyclic sibling identity failed");
        std::cout << "h=" << h << " raw=" << counts.raw
                  << " defect=" << counts.defect << std::endl;
        prev = counts;
    }
}
