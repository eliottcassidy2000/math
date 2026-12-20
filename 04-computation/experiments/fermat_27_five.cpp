// Full F5 control. Enumerate one representative per doubling orbit.
// Build with GMP as in research/fermat-27-synthesis.md.
#include <algorithm>
#include <gmp.h>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
constexpr U P = (U{1} << 32) + 1, p = 641, q = 6700417;
constexpr U L = (P-1) / 128;
static_assert(P == p*q);
constexpr int width = 32;

void check(bool b) {
    if (!b) throw std::logic_error("F5 control failed");
}
U mul(U a, U b) {
    if (a == P-1) return b ? P-b : 0;
    U c = a*b;  // a < 2^32, b <= 2^32
    U lo = c & (P-2), hi = c >> 32;
    return lo < hi ? lo+P-hi : lo-hi;
}
U power(U a, U n) {
    U t = 1;
    for (; n; n >>= 1, a = mul(a,a))
        if (n & 1) t = mul(t,a);
    return t;
}
U h(U x) { return __builtin_parityll(x-1); }

struct Stats {
    U y = power(3,L/2), z = mul(y,y);
    U orbits = 0, changes = 0, odd = 0, linear = 0;
    std::array<U, width> hits{};
    U bit(U x) const { return h(x) ^ h(mul(y,x)); }
    void add(U x) {
        ++orbits;
        U v = bit(x);
        changes += v;
        odd += h(x) ^ h(mul(z,mul(z,x)));
        linear += h(x) ^ h(mul(27,x));
        if (!v) return;
        U t = mul(27,x), prev = bit(t);
        for (int j=0; j<width; ++j) {
            t = mul(z,t);
            U next = bit(t);
            hits[j] += prev ^ next;
            prev = next;
        }
    }
};

// Pack a binary polynomial into base 2^24. Every ordinary product
// coefficient is at most 87245, so integer carries cannot mix positions.
struct Correlation {
    std::vector<unsigned char> seen = std::vector<unsigned char>((P-1)/64);
    std::array<U,p> scale{}, block{};
    std::vector<U> sum = std::vector<U>(87245);
    std::array<U,3> cycles{};
    void prepare() {
        U n = 0;
        for (U a=1; a<p; ++a) {
            if (scale[a]) continue;
            U r = a;
            for (int i=0; i<64; ++i) {
                scale[r] = power(2,(64-i)%64);
                block[r] = n*q;
                r = 2*r%p;
            }
            ++n;
        }
        check(n == 10);
    }
    U address(U x) const {
        if (x%p) return block[x%p]+mul(x,scale[x%p])/p;
        U r = x/p, a = r;
        for (int i=1; i<64; ++i) {
            r = 2*r%q;
            a = std::min(a,r);
        }
        // Nonzero multiples of p are handled by a separate array.
        return a;
    }
    std::vector<unsigned char> multiples = std::vector<unsigned char>(q);
    void run(U x, const Stats& s) {
        auto& used = x%p ? seen : multiples;
        if (used[address(x)]) return;
        U y = x, len = x%p == 0 ? 17449 : x%q == 0 ? 5 : 87245;
        ++cycles[len==5 ? 0 : len==17449 ? 1 : 2];
        std::vector<unsigned char> a(3*len), b(3*len), out(6*len);
        for (U i=0; i<len; ++i) {
            U pos = address(y);
            check(!used[pos]);
            used[pos] = 1;
            a[3*(len-1-i)] = s.bit(y);
            U t = mul(27,y);
            b[3*i] = s.bit(t)^s.bit(mul(s.z,t));
            y = mul(s.z,y);
        }
        check(y == x);
        mpz_t f,g;
        mpz_inits(f,g,nullptr);
        mpz_import(f,a.size(),-1,1,0,0,a.data());
        mpz_import(g,b.size(),-1,1,0,0,b.data());
        mpz_mul(f,f,g);
        check(mpz_sizeinbase(f,2) <= out.size()*8);
        mpz_export(out.data(),nullptr,-1,1,0,0,f);
        mpz_clears(f,g,nullptr);
        auto coeff = [&](U i) -> U {
            return out[3*i] + (out[3*i+1]<<8) + (out[3*i+2]<<16);
        };
        for (U i=0; i<sum.size(); ++i) {
            U r=i%len;
            sum[i] += coeff(len-1+r) + (r ? coeff(r-1) : 0);
        }
    }
    void report(const Stats& s) const {
        check(cycles[0] == 2 && cycles[1] == 6 && cycles[2] == 768);
        for (int j=0; j<width; ++j) check(sum[j] == s.hits[j]);
        U ones=0, streak=0, first=0, longest=0;
        for (U i=0; i<sum.size(); ++i) {
            if (sum[i] & 1) {
                ++ones;
                if (++streak>longest) {
                    first=i+1-streak;
                    longest=streak;
                }
            } else streak=0;
        }
        check((ones & 1) == 0 && !(sum[0]&1));
        std::cout << "ones " << ones << " zeros " << sum.size()-ones
                  << " longest cyclic ones " << longest << " first begins " << first << '\n';
        for (U v : sum) std::cout << (v & 1);
        std::cout << '\n';
    }
};

int main() {
    Correlation corr;
    corr.prepare();
    Stats s;
    check(s.y == 2861695674ULL && s.z == 2995335231ULL);
    check(power(s.z,87245) == 1);
    for (U d=2; d*d<=17449; ++d) check(17449%d != 0);
    for (U d : {5ULL,17449ULL}) check(power(s.z,87245/d) != 1);
    // Where p does not divide x, fix its representative modulo p,
    // and take all q lifts. Then handle p times nonzero residues mod q.
    for (U base : {p,q}) {
        std::vector<bool> seen(base);
        for (U a=1; a<base; ++a) {
            if (seen[a]) continue;
            U r = a;
            for (int j=0; j<64; ++j) {
                check(!seen[r]);
                seen[r] = true;
                r = 2*r % base;
            }
            check(r == a);
            if (base == p)
                for (U x=a; x<P; x+=p) { s.add(x); corr.run(x,s); }
            else { s.add(p*a); corr.run(p*a,s); }
        }
    }
    check(s.orbits == (P-1)/64 && s.linear%2 == 1 && s.changes%2 == 0);
    std::cout << "orbits " << s.orbits << " q ones " << s.changes
              << " odd four-blocks " << s.odd << " D27 ones " << s.linear << '\n';
    for (int i=0; i<width; ++i) std::cout << (i ? " " : "") << s.hits[i];
    std::cout << '\n';
    for (U v : s.hits) std::cout << (v & 1);
    std::cout << '\n';
    corr.report(s);
}
