// Every doubling orbit of F5. Run with a C++17 compiler and -O3.
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using u64 = std::uint64_t;

void require(bool condition) {
    if (!condition) throw std::runtime_error("failed F5 layer check");
}

int main() {
    constexpr u64 p = 641, q = 6700417, P = p*q;
    static_assert(P == (1ULL<<32)+1);
    std::vector<bool> square(q), seen_p(p), seen_q(q);
    for (u64 i=1; i<q; ++i) square[i*i%q] = true;
    require(square[2] && square[3]);
    // Direct projected window on both sides of floor(P/6). Subtract
    // multiples of p from the q-square count by a second prefix table.
    using i64 = std::int64_t;
    std::vector<bool> s1(q+1), sp(q+1);
    for (u64 i=0; i<q; ++i) {
        s1[i+1] = s1[i] ^ square[i];
        sp[i+1] = sp[i] ^ square[p*i%q];
    }
    require(!s1[q] && !sp[q]);
    constexpr i64 M=P/6, Q=q, R=p;
    auto reduced = [](i64 a) { return (a%Q+Q)%Q; };
    auto miss = [&](i64 r) {
        return r!=0 && (r%R==0 || !square[reduced(r)]);
    };
    auto projected = [&](i64 j) {
        // -p < j < p, inclusive interval [j,2M+j].
        return (j>0) ^ s1[reduced(j)] ^ s1[reduced(2*M+j+1)]
                    ^ sp[j>0] ^ sp[reduced((2*M+j)/R+1)];
    };
    i64 first=1, best=P;
    while (!miss(first)) ++first;
    for (i64 j=-R+1; j<R-1; ++j) {
        bool turn=projected(j)!=projected(j+1);
        require(turn==(miss(j)^miss(3*j-2)));
        i64 label=3*j-2;
        if (label<0) label=-label;
        if (turn && label<best) best=label;
    }
    require(first==best && first<R-2);
    std::cout << "first miss and first boundary label " << first << ' ' << best << '\n';
    // Per weight, split into occupied, unused unit, nonzero nonunit.
    std::array<std::array<u64,3>,17> counts{};
    // Pairing matrix on branches and height displacements 3,5.
    // Compute the pile height from the two local square fibers.
    std::vector<bool> square_p(p);
    for (u64 i=1; i<p; ++i) square_p[i*i%p] = true;
    require(!square_p[3] && square_p[5] && square[3] && !square[5]);
    unsigned pairing[2][2]{};
    auto visit = [&](u64 r, unsigned lane) {
        u64 bits = (r-1)^((3*r)%P-1);
        const unsigned w = __builtin_popcountll(bits);
        require(w >= 1 && w <= 16);
        ++counts[w][lane];
        unsigned axes = (r%p!=0)+2*(r%q!=0);
        unsigned label = axes & ((!square_p[r%p])+2*(!square[r%q]));
        unsigned fiber = 1U << __builtin_popcount(axes);
        unsigned initial = label ? 0 : fiber;
        auto monomial = [](unsigned n) { return n ? (1U<<n) : 0U; };
        for (unsigned i=0; i<2; ++i) {
            unsigned second = (label==((1U<<i)&axes)) ? fiber : 0;
            unsigned weight = monomial(initial+second)^monomial(2*initial);
            for (unsigned j=0; j<2; ++j) {
                u64 t=3+2*j;
                if (__builtin_parityll((r-1)^((t*t*r)%P-1)))
                    pairing[i][j] ^= weight;
            }
        }
    };
    // A nonzero p projection has a free orbit of length 64. Retain
    // its least representative, with every q projection exactly once.
    for (u64 i=1; i<p; ++i) {
        if (seen_p[i]) continue;
        u64 j = i;
        for (int t=0; t<64; ++t, j=2*j%p) {
            require(!seen_p[j]);
            seen_p[j] = true;
        }
        require(j==i);
        for (u64 r=i; r<P; r+=p) {
            u64 v = r%q;
            visit(r, v == 0 ? 2 : (square[v] ? 0 : 1));
        }
    }
    // On the remaining axis, r=p*i. Double i modulo q.
    for (u64 i=1; i<q; ++i) {
        if (seen_q[i]) continue;
        u64 j = i;
        for (int t=0; t<64; ++t, j=2*j%q) {
            require(!seen_q[j]);
            seen_q[j] = true;
        }
        require(j==i);
        visit(p*i,2);
    }
    u64 total=0, occupied=0;
    std::array<u64,3> odd{};
    std::cout << "weight  occupied  unused  proper_nonunit\n";
    for (unsigned w=1; w<=16; ++w) {
        std::cout << w;
        for (unsigned j=0; j<3; ++j) {
            const auto c = counts[w][j];
            std::cout << ' ' << c;
            total += c;
            if (j==0) occupied += c;
            if (w%2) odd[j] += c;
        }
        std::cout << '\n';
    }
    require(pairing[0][0]==16 && pairing[1][1]==16);
    require(pairing[0][1]==0 && pairing[1][0]==0);
    std::cout << "height pairing on 3,5 equals Y^4 times the identity\n";
    require(total*64==P-1 && occupied*128==(p-1)*(q-1));
    require((odd[0]&1)==0 && (odd[1]&1)==0 && (odd[2]&1)==1);
    require((odd[0]+odd[1]+odd[2])*64==2147448384ULL);
    std::cout << "odd " << odd[0] << ' ' << odd[1] << ' ' << odd[2] << '\n';
}
