// Genuine digit flips and cyclic ranks at F5. Standard C++17, no prior word file.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using I = std::uint64_t;
using Bits = std::vector<unsigned char>;
using Counts = std::array<I, 4>;
constexpr I P = (I{1} << 32) + 1, p = 641, q = 6700417, L = (P-1)/128;
constexpr int b = 87245, r = 128*b, lag = (2*L)%r;
static_assert(P == p*q && (p-1)*(q-1) == I{6}*r*64 && lag == 104704);

void check(bool ok) {
    if (!ok) throw std::logic_error("F5 flip-site control failed");
}
I mul(I a, I b) {
    if (a == P-1) return b ? P-b : 0;
    I v = a*b, lo = v & (P-2), hi = v >> 32;
    return lo < hi ? lo+P-hi : lo-hi;
}
I power(I a, I j) {
    I v = 1;
    for (; j; j >>= 1, a = mul(a,a)) if (j & 1) v = mul(a,v);
    return v;
}
int h(I x) { return __builtin_parityll(x-1); }
const I y = power(3,L/2), z = mul(y,y);
bool prime(I x) {
    for (I i = 2; i*i <= x; ++i) if (x%i == 0) return false;
    return x > 1;
}
void controls() {
    check(prime(p) && prime(q) && prime(17449) && b == 5*17449);
    check(power(3,r) == 1 && power(3,lag) == mul(z,z));
    for (I d : {2,5,17449}) {
        I a = power(3,r/d);
        for (int i = 0; i < 64; ++i) check(a != power(2,i));
    }
    check(power(2,32) == P-1 && std::gcd(lag,r) == 128 &&
          std::gcd(lag+6,r) == 10);
    for (int v : {2,3}) check(power(v,(q-1)/6)%q == 1);
}

// Binary polynomial gcd with the squarefree part of T^r+1.
using Poly = std::vector<I>;
int degree(const Poly& a) {
    for (int i = int(a.size())-1; i >= 0; --i)
        if (a[i]) return 64*i + 63 - __builtin_clzll(a[i]);
    return -1;
}
void subtract(Poly& a, const Poly& c, int len, int shift) {
    int head = shift/64, bits = shift%64;
    for (int i = 0; i <= len/64; ++i) {
        a[head+i] ^= c[i] << bits;
        if (bits) a[head+i+1] ^= c[i] >> (64-bits);
    }
}
I odd_gcd(const Bits& heights) {
    Poly a(b/64+2), c(b/64+2);
    a[0] ^= 1;
    a[b/64] ^= I{1} << (b%64);
    for (int i = 0; i < r; ++i) {
        int j = i%b;
        c[j/64] ^= I(heights[i]) << (j%64);
    }
    int m = degree(a), n = degree(c);
    while (n >= 0) {
        if (m < n) {
            a.swap(c);
            std::swap(m,n);
            if (n < 0) break;
        }
        subtract(a,c,n,m-n);
        m = degree(a);
    }
    check(m >= 0 && m < 64);
    return a[0];
}

// K_i uses the multiplier 27*z^i. Nonunits contribute to the global bit.
Counts hits{}, pair_counts{}, prefix_counts{};
void nonunits(I base) {
    std::vector<bool> seen(base);
    for (I a = 1; a < base; ++a) {
        if (seen[a]) continue;
        I v = a;
        for (int i = 0; i < 64; ++i) {
            check(!seen[v]);
            seen[v] = true;
            v = 2*v % base;
        }
        check(v == a);
        I x = (P/base)*a;
        auto bit = [](I t) { return h(t)^h(mul(y,t)); };
        I w = mul(mul(27,y),x);
        for (int i = 0; i < 4; ++i) {
            I next = mul(z,w);
            hits[i] += bit(x) & (bit(w)^bit(next));
            w = next;
        }
    }
}
void cycle(I a) {
    Bits H(r), Q(r), D(r);
    Counts pairs{};
    I v = a;
    std::array<I,10> fold{};
    for (int i = 0; i < r; ++i) {
        H[i] = h(v);
        fold[i%10] += H[i];
        v = mul(3,v);
    }
    check(v == a);
    I divisor = odd_gcd(H);
    check(divisor == (a == 19 ? 33 : 3));
    if (a == 19) {
        for (int i = 0; i < 10; ++i) check((fold[i]&1) == (i==3 || i==8));
    }
    constexpr int half = (L/2)%r, step = L%r;
    for (int i = 0; i < r; ++i) {
        Q[i] = H[i]^H[(i+half)%r];
        D[i] = H[(i+3)%r]^H[(i+3+lag)%r]^H[(i+r-3)%r]^H[(i+r-3-lag)%r];
    }
    for (int i = 0; i < r; ++i) {
        if (Q[i]) {
            int j = (i+3+half)%r;
            for (int t = 0; t < 4; ++t) {
                int k = (j+step)%r;
                hits[t] += Q[j]^Q[k];
                j = k;
            }
        }
        ++pairs[2*D[i]+D[(i+3)%r]];
        // Raw prefixes without their common constants.
        int one = H[i]^H[(i+2*lag)%r], two = H[i]^H[(i+4*lag)%r];
        ++prefix_counts[2*one+two];
    }
    std::cout << "cycle " << a << " gcd bits " << divisor << " pairs";
    for (int j = 0; j < 4; ++j) {
        pair_counts[j] += pairs[j];
        std::cout << ' ' << pairs[j];
    }
    std::cout << '\n';
    if (a == 1) check(D[0] == 1 && D[3] == 1);
}
int main() {
    controls();
    nonunits(p);
    nonunits(q);
    std::set<I> classes;
    for (I a : {1,5,7,11,19,25}) {
        check(classes.insert(power(a,(q-1)/6)%q).second);
        cycle(a);
    }
    check(pair_counts == Counts{16751492,16750844,16750844,16750980});
    std::cout << "global product counts";
    for (int i = 0; i < 4; ++i) {
        check((hits[i]&1) == (i != 1));
        std::cout << ' ' << hits[i];
    }
    std::cout << "\nordered tuples\n";
    for (int i = 0; i < 4; ++i) {
        int d = i/2, e = i%2;
        std::cout << 1 << (1^d) << (1^e) << (d^e) << ' ' << pair_counts[i] << '\n';
    }
    // Both prefixes include the offset one. Multiplication by 27 permutes sites.
    std::reverse(prefix_counts.begin(),prefix_counts.end());
    check(prefix_counts == Counts{16751092,16751286,16751092,16750690});
    std::cout << "prefixes G1,G2";
    for (I v : prefix_counts) std::cout << ' ' << v;
    std::cout << '\n';
}
