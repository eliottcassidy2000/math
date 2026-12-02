// Reads tail_targets.py --emit, independently evaluates weighted bit inversions,
// and checks the common-gap condition before combining different switch gaps.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

struct Kernel { int h, response, endpoint, diff; };
struct Seed { int h, response, starts, deleted, covers, marked, ends, strong; };
struct WordCounts { int base, linear, inversion, odd, strong; };

// For each set bit j, sum the weights of earlier zero bits i.  The adjacent
// pair has weight 2, and a pair at distance k >= 2 has weight 2^(k-1).
int inversion_sum(unsigned word) {
    int total = 0;
    for (unsigned j = 1; (word >> j) != 0; ++j) {
        if (((word >> j) & 1) == 0) continue;
        for (unsigned i = 0; i < j; ++i) {
            if (((word >> i) & 1) == 0)
                total += j-i == 1 ? 2 : 1 << (j-i-1);
        }
    }
    return total;
}

int main(int argc, char** argv) {
    if (argc != 2) throw std::invalid_argument("supply a positive target ceiling");
    const int limit = std::stoi(argv[1]);
    if (limit < 7 || limit > 100000000)
        throw std::invalid_argument("supported ceilings are 7 through 100000000");
    int nk, ns;
    if (!(std::cin >> nk >> ns) || nk < 1 || ns < 1) throw std::invalid_argument("missing bank");
    std::vector<Kernel> kernels(nk);
    for (auto& k : kernels)
        if (!(std::cin >> k.h >> k.response >> k.endpoint >> k.diff)) throw std::invalid_argument("bad kernel");
    std::map<int,std::vector<WordCounts>> by_gap;
    int min_linear = limit;
    for (int i = 0; i < ns; ++i) {
        Seed s;
        if (!(std::cin >> s.h >> s.response >> s.starts >> s.deleted >> s.covers >> s.marked >> s.ends >> s.strong))
            throw std::invalid_argument("bad seed");
        for (const auto& k : kernels) {
            WordCounts c{k.h*s.h + k.response*s.response - k.endpoint*s.starts,
                         k.h*s.marked + k.response*s.covers, k.h*s.deleted,
                         k.h*(s.deleted-s.ends), s.strong};
            if (c.linear <= 0 || c.odd < 0 || c.base <= 0 || c.base % 2 == 0)
                throw std::logic_error("invalid transfer");
            if (c.base <= limit) {
                by_gap[k.diff*s.starts].push_back(c);
                min_linear = std::min(min_linear, c.linear);
            }
        }
    }
    std::vector<int> inv(limit/min_linear+1);
    for (size_t y = 1; y < inv.size(); ++y) inv[y] = inversion_sum(y);
    std::vector<bool> prime(limit+1,true);
    prime[0] = prime[1] = false;
    for (int p = 2; p <= limit/p; ++p)
        if (prime[p]) for (int j = p*p; j <= limit; j += p) prime[j] = false;
    std::vector<int> primes, pairs;
    for (int p = 3; p <= limit; p += 2) {
        if (!prime[p] || p == 7) continue;
        primes.push_back(p);
        if (p != 3 && p <= limit/7) pairs.push_back(p);
    }

    // Counts are positive and odd. Indexing by h/2 halves the memory footprint.
    const int bins = (limit+1)/2;
    std::vector<unsigned char> any(bins), same(pairs.size());
    int remaining_interval = std::max(0, bins-2635);
    int interval_cap = 0, last_new_target = 0;
    int loss_two = 0;
    const std::vector<int> selected_gaps{2, 4, 8, 14, 16, 32, 64, 128, 256};
    for (const auto& group : by_gap) {
        std::vector<unsigned char> current(bins);
        for (const auto& c : group.second) {
            if (c.strong) current[c.base/2] = 1;
            const int ymax = (limit-c.base)/c.linear;
            for (int y = 1; y <= ymax; ++y) {
                const int64_t h = c.base + int64_t(c.linear)*y + int64_t(c.inversion)*inv[y] + c.odd*(y%2);
                if (h <= limit) current[h/2] = 1;
            }
        }
        for (int i = 0; i < bins; ++i) {
            if (current[i] && !any[i]) {
                any[i] = 1;
                if (2*i+1 >= 5271) {
                    --remaining_interval;
                    last_new_target = 2*i+1;
                }
            }
        }
        if (!remaining_interval && interval_cap == 0 && bins > 2635) interval_cap = group.first;
        if (std::find(selected_gaps.begin(), selected_gaps.end(), group.first) != selected_gaps.end()) {
            const auto exact = std::count(current.begin(), current.end(), 1);
            auto last_missing = std::find(any.rbegin(), any.rend(), 0);
            int largest = (last_missing == any.rend()) ? 0 : 2*(bins-1-static_cast<int>(last_missing-any.rbegin()))+1;
            std::cout << "loss " << group.first << ", exact hits " << exact
                      << ", largest odd missing with loss at most this " << largest << "\n";
        }
        for (size_t i = 0; i < pairs.size(); ++i) {
            const int p = pairs[i];
            if (current[p/2] && current[(7*p)/2]) {
                same[i] = 1;
                if (group.first == 2) ++loss_two;
            }
        }
    }
    int missing = 0, last = 0, p_hits = 0, q_hits = 0, pair_hits = 0, last_p = 0, last_q = 0, last_unpaired_gap_p = 0;
    for (int i = 0; i < bins; ++i) if (!any[i]) { ++missing; last = 2*i+1; }
    for (int p : primes) {
        if (any[p/2]) ++p_hits; else last_p = p;
    }
    for (size_t i = 0; i < pairs.size(); ++i) {
        const int p = pairs[i];
        if (any[(7*p)/2]) ++q_hits; else last_q = 7*p;
        pair_hits += any[p/2] && any[(7*p)/2];
        if (!same[i]) last_unpaired_gap_p = p;
    }
    std::cout << "least gap cap covering all odds from 5271, or 0 if incomplete: " << interval_cap
              << ", final target requiring that cap " << last_new_target << "\n";
    std::cout << "ceiling " << limit << ", odd hits " << bins-missing << ", missing " << missing << ", largest missing " << last
              << "\nprimes " << p_hits << "/" << primes.size() << ", largest missing " << last_p
              << "\nseptuples " << q_hits << "/" << pairs.size() << ", largest missing " << last_q
              << "\nboth " << pair_hits << "/" << pairs.size() << ", same loss " << std::count(same.begin(),same.end(),1)
              << ", largest p lacking a common loss " << last_unpaired_gap_p << ", specifically loss 2 " << loss_two << "\n";
}
