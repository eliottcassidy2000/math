// Every circular parent is an extension of the board obtained by deleting an
// endpoint of the edit. Count all potential placements of that endpoint at once.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Count = std::uint64_t;
using Mask = unsigned;
constexpr Count target = 458759;

std::vector<Mask> expand(const std::vector<int>& sizes) {
    std::vector<int> block;
    for (int i = 0; i < static_cast<int>(sizes.size()); ++i)
        block.insert(block.end(), sizes[i], i);
    unsigned n = block.size(), k = sizes.size();
    std::vector<Mask> out(n);
    for (unsigned i = 0; i < n; ++i) for (unsigned j = 0; j < n; ++j) {
        unsigned d = (block[j] - block[i] + k) % k;
        if ((d == 0 && i < j) || (d && d <= k/2)) out[i] |= 1u << j;
    }
    return out;
}

std::vector<std::uint32_t> ends(const std::vector<Mask>& incoming) {
    unsigned n = incoming.size(), size = 1u << n;
    std::vector<std::uint32_t> dp(n*size);
    for (Mask m = 1; m < size; ++m) for (Mask sites = m; sites; sites &= sites-1) {
        int j = __builtin_ctz(sites);
        Mask prev = m ^ (1u << j);
        Count ways = !prev;
        for (Mask b = prev & incoming[j]; b; b &= b-1)
            ways += dp[n*prev + __builtin_ctz(b)];
        if (ways > target) throw std::runtime_error("outside the deletion downset");
        dp[n*m+j] = ways;
    }
    return dp;
}

struct Apex {
    std::vector<Count> start, end;
    std::vector<std::vector<Count>> between;
    explicit Apex(const std::vector<Mask>& out) {
        unsigned n = out.size(), full = (1u << n)-1;
        std::vector<Mask> in(n);
        for (unsigned i = 0; i < n; ++i) in[i] = full ^ (1u<<i) ^ out[i];
        auto e = ends(in), s = ends(out);
        end.assign(e.end()-n, e.end());
        start.assign(s.end()-n, s.end());
        if (std::accumulate(end.begin(), end.end(), Count(0)) > target)
            throw std::runtime_error("oversized deletion height");
        between.assign(n,std::vector<Count>(n));
        for (Mask m = 1; m < full; ++m) {
            Mask other = full ^ m;
            for (Mask a = m; a; a &= a-1) {
                int i = __builtin_ctz(a);
                Count first = e[n*m+i];
                if (!first) continue;
                for (Mask b = other; b; b &= b-1) {
                    int j = __builtin_ctz(b);
                    between[i][j] += first*s[n*other+j];
                }
            }
        }
    }
    Count height(Mask q) const {
        Count h = 0;
        for (unsigned i = 0; i < start.size(); ++i) {
            if ((q >> i) & 1) { h += start[i]; continue; }
            h += end[i];
            for (Mask b = q; b; b &= b-1) h += between[i][__builtin_ctz(b)];
        }
        return h;
    }
};

std::vector<Mask> circular_extensions(const std::vector<Mask>& out) {
    unsigned n = out.size(), full = (1u<<n)-1;
    Mask signs = full ^ 1u ^ out[0];
    std::vector<int> order(n,-1);
    for (unsigned i = 0; i < n; ++i) {
        Mask change = ((signs >> i) & 1) ? (full ^ signs) : signs;
        unsigned pos = n-1-__builtin_popcount(out[i] ^ change);
        if (order.at(pos) != -1) throw std::runtime_error("noncircular input");
        order[pos] = i;
    }
    if (order.front() != 0) throw std::runtime_error("incorrect anchor");
    std::vector<Mask> result;
    Mask q = signs;
    for (unsigned i = n-1; i > 0; --i) {
        result.push_back(q);
        result.push_back(full ^ q);
        q ^= 1u << order[i];
    }
    result.push_back(q);
    result.push_back(full ^ q);
    return result;
}

// Enumerate all possible apex orientations by evaluating the quadratic one bit
// at a time. Each hit is compared with every circular placement of that apex.
void incident_distance(const Apex& apex, const std::vector<Mask>& parents,
                       const std::string& label, int& best, long& hits) {
    unsigned n = apex.start.size(), size = 1u<<n;
    std::vector<std::int64_t> linear(n), values(size);
    values[0] = apex.height(0);
    for (unsigned i = 0; i < n; ++i)
        linear[i] = static_cast<std::int64_t>(apex.height(1u<<i)) - values[0];
    for (Mask q = 1; q < size; ++q) {
        int i = __builtin_ctz(q);
        Mask prev = q & (q-1);
        auto h = values[prev] + linear[i];
        for (Mask bits = prev; bits; bits &= bits-1) {
            int j = __builtin_ctz(bits);
            h -= static_cast<std::int64_t>(apex.between[i][j] + apex.between[j][i]);
        }
        values[q] = h;
        if (h != target) continue;
        ++hits;
        for (Mask parent : parents) {
            int distance = __builtin_popcount(parent ^ q);
            if (distance >= best) continue;
            best = distance;
            std::cout << "incident witness: blocks " << label << " parent " << parent
                      << " target " << q << " distance " << distance
                      << " original height " << apex.height(parent) << '\n';
        }
    }
}

int main(int argc, char** argv) {
    bool all = argc == 2 && std::string(argv[1]) == "--incident-distance";
    if (argc != 1 && !all) return 2;
    int best = 100;
    long incident_hits = 0;
    long shapes = 0, tested = 0, candidates = 0;
    std::array<long,22> by_parent_order{};
    for (std::string line; std::getline(std::cin,line); ) {
        std::istringstream input(line);
        std::vector<int> sizes;
        for (int a; input >> a; ) {
            if (a < 1 || a > 20) return 2;
            sizes.push_back(a);
        }
        int n = std::accumulate(sizes.begin(),sizes.end(),0);
        if (sizes.size() < 3 || sizes.size()%2 == 0 || n > 20) return 2;
        auto out = expand(sizes);
        Apex apex(out);
        ++shapes;
        auto parents = circular_extensions(out);
        if (all) {
            incident_distance(apex, parents, line, best, incident_hits);
            continue;
        }
        for (Mask q : parents) for (int v = 0; v < n; ++v) {
            ++tested;
            ++by_parent_order[n+1];
            if (apex.height(q ^ (1u<<v)) != target) continue;
            std::cout << "hit " << line << " apex " << q << " toggle " << v
                      << " old height " << apex.height(q) << '\n';
            ++candidates;
        }
    }
    if (all) {
        // Forced prefix sources and suffix sinks in the target can be removed.
        // A transitive remainder that begins in Q and ends outside Q has
        // at least 2^(n-2) paths, hence n<=20 for this target.
        for (int n = 2; n <= 20; ++n) {
            auto out = expand({n});
            incident_distance(Apex(out), circular_extensions(out), std::to_string(n),
                              best, incident_hits);
        }
        std::cout << "deletion types " << shapes << " plus transitive sizes 2..20, "
                  << "target apex orientations " << incident_hits << ", minimum "
                  << best << '\n';
        return shapes == 526 ? 0 : 2;
    }
    for (int n = 0; n < 22; ++n) if (by_parent_order[n])
        std::cout << "order " << n << " checks " << by_parent_order[n] << '\n';
    std::cout << "deletion types " << shapes << ", marked extensions " << tested
              << ", hits " << candidates << '\n';
    return shapes == 526 ? 0 : 2;
}
