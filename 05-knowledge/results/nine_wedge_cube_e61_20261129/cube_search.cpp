// Read gentourng -q 9. Count ordinary directed Hamilton orders on both sides
// of every physical edge using small, exact Walsh tables for contact words.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

using Word = std::uint64_t;
using Table = std::vector<int>;

int edge_bit(int i, int j) {
    if (i > j) std::swap(i, j);
    return 1 << (j*(j-1)/2 + i);
}

struct Relabel {
    int representative;
    std::vector<int> destination;
};

// The first word in each isomorphism class is its representative.
std::vector<Relabel> classify(int n) {
    int limit = 1 << (n*(n-1)/2);
    std::vector<Relabel> records(limit, {-1, {}});
    for (int word = 0; word < limit; ++word) {
        if (records[word].representative >= 0) continue;
        std::vector<int> p(n);
        std::iota(p.begin(), p.end(), 0);
        do {
            int image = 0;
            for (int i = 0; i < n; ++i) {
                for (int j = i+1; j < n; ++j) {
                    bool reversed = word & edge_bit(i,j);
                    if (reversed != (p[i] > p[j])) image |= edge_bit(p[i],p[j]);
                }
            }
            records[image] = {word,p};
        } while (std::next_permutation(p.begin(), p.end()));
    }
    return records;
}

Table contact_heights(int core, int outside, int m) {
    int n = 5+m;
    int limit = 1 << (5*m);
    Table spectrum(limit);
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    do {
        int constrained = 0, must_reverse = 0;
        bool possible = true;
        for (int i = 1; i < n; ++i) {
            int u = order[i-1], v = order[i];
            int lo = std::min(u,v), hi = std::max(u,v);
            if (hi < 5) {
                possible = bool(core & edge_bit(lo,hi)) == (u>v);
            } else if (lo >= 5) {
                possible = bool(outside & edge_bit(lo-5,hi-5)) == (u>v);
            } else {
                int contact = 1 << (5*(hi-5)+lo);
                constrained |= contact;
                if (u>v) must_reverse |= contact;
            }
            if (!possible) break;
        }
        if (!possible) continue;
        int weight = 1 << (n-1-__builtin_popcount(static_cast<unsigned>(constrained)));
        for (int s = constrained;; s = (s-1)&constrained) {
            bool negative = __builtin_parity(static_cast<unsigned>(s & must_reverse));
            spectrum[s] += negative ? -weight : weight;
            if (!s) break;
        }
    } while (std::next_permutation(order.begin(), order.end()));
    for (int step = 1; step < limit; step *= 2) {
        for (int first = 0; first < limit; first += 2*step) {
            for (int i = first; i < first+step; ++i) {
                int a = spectrum[i], b = spectrum[i+step];
                spectrum[i] = a+b;
                spectrum[i+step] = a-b;
            }
        }
    }
    for (int& h : spectrum) {
        assert(h % (1 << (n-1)) == 0);
        h >>= n-1;
        assert(h > 0 && h <= UINT16_MAX && h%2 == 1);
    }
    return spectrum;
}

class PathLookup {
    int m, outer_bits, shift;
    std::vector<std::vector<std::vector<std::uint16_t>>> tables;
    std::array<std::array<int,32>,1024> columns{};
    std::array<int,1024> core_id{};
    std::array<int,64> outer_id{};
    std::vector<std::array<int,4>> offsets;
public:
    explicit PathLookup(int m_) : m(m_), outer_bits(m*(m-1)/2), shift(10+outer_bits) {
        auto cores = classify(5), outer = classify(m);
        int nc = 0, no = 0;
        for (int t = 0; t < (int)cores.size(); ++t) {
            auto& [rep,p] = cores[t];
            core_id[t] = (rep==t) ? nc++ : core_id[rep];
            for (int x = 0; x < 32; ++x) {
                for (int i = 0; i < 5; ++i) columns[t][x] |= ((x>>p[i])&1) << i;
            }
        }
        offsets.resize(outer.size());
        for (int t = 0; t < (int)outer.size(); ++t) {
            auto& [rep,p] = outer[t];
            outer_id[t] = (rep==t) ? no++ : outer_id[rep];
            for (int i = 0; i < m; ++i) offsets[t][i] = 5*p[i];
        }
        tables.resize(nc);
        for (int b = 0; b < (int)cores.size(); ++b) if (b==cores[b].representative) {
            for (int e = 0; e < (int)outer.size(); ++e) if (e==outer[e].representative) {
                auto h = contact_heights(b,e,m);
                tables[core_id[b]].emplace_back(h.begin(),h.end());
            }
        }
    }
    int height(Word t) const {
        int b = t&1023, e = (t>>10)&((1<<outer_bits)-1), x = t>>shift;
        int y = 0;
        for (int j = 0; j < m; ++j) y |= columns[b][(x>>offsets[e][j])&31] << (5*j);
        return tables[core_id[b]][outer_id[e]][y];
    }
    Word edge(int i, int j) const {
        if (j<5) return edge_bit(i,j);
        if (i>=5) return Word(edge_bit(i-5,j-5)) << 10;
        return Word(1) << (shift+5*(j-5)+i);
    }
};

int main(int argc, char** argv) {
    int n = argc>1 ? std::atoi(argv[1]) : 9;
    if (n<5 || n>9) return 2;
    PathLookup lookup(n-5);
    std::vector<Word> edges;
    for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) edges.push_back(lookup.edge(i,j));

    long long bases = 0, moves = 0, squares = 0, triangles = 0, parallel = 0;
    int best_faces = 0, minimum_error = 1000000;
    std::string s;
    while (std::cin >> s) {
        if (s.size()!=edges.size() || s.find_first_not_of("01")!=std::string::npos) return 2;
        Word t = 0;
        for (int i = 0; i < (int)s.size(); ++i) if (s[i]=='0') t |= edges[i];
        int h = lookup.height(t);
        ++bases;
        std::vector<int> up;
        for (int i = 0; i < (int)edges.size(); ++i) if (lookup.height(t^edges[i])==h+2) up.push_back(i);
        moves += up.size();
        for (int a : up) for (int b : up) if (a<b) {
            Word x = edges[a], y = edges[b];
            if (lookup.height(t^x^y)!=h+4) continue;
            ++squares;
            std::cout << "S " << n << ' ' << h << ' ' << s << ' ' << a << ' ' << b << '\n';
            for (int c = 0; c < (int)edges.size(); ++c) if (c!=a && c!=b) {
                Word v = t^edges[c];
                std::array<int,4> gain = {lookup.height(v)-h, lookup.height(v^x)-h-2,
                    lookup.height(v^y)-h-2, lookup.height(v^x^y)-h-4};
                if (gain[0] && std::all_of(gain.begin(),gain.end(),[&](int g){return g==gain[0];})) ++parallel;
                if (c>b && gain[0]==2 && gain[1]==2 && gain[2]==2) ++triangles;
                int matches = std::count(gain.begin(),gain.end(),2);
                int error = 0;
                for (int g : gain) error += std::abs(g-2);
                best_faces = std::max(best_faces,matches);
                minimum_error = std::min(minimum_error,error);
            }
        }
    }
    std::cout << "# order bases moves squares compatible_triples parallel_nonzero max_matches min_l1\n";
    std::cout << "# " << n << ' ' << bases << ' ' << moves << ' ' << squares << ' ' << triangles
              << ' ' << parallel << ' ' << best_faces << ' ' << minimum_error << '\n';
    const int expected[] = {12,56,456,6880,191536};
    return bases==expected[n-5] ? 0 : 1;
}
