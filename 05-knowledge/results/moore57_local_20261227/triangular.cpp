// Exact one-sided sieve. Tests all factorial indices from 0 through 2^25.
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using U = uint32_t;
using W = uint64_t;
constexpr U N = 1u << 25;

bool prime(U p) {
    if (p < 2) return false;
    for (U d = 2; W(d)*d <= p; ++d) if (p%d == 0) return false;
    return true;
}

bool square(U a, U p) {
    if (a == 0) return true;
    U s = 1;
    for (U e = (p-1)/2; e; e /= 2) {
        if (e%2) s = W(s)*a % p;
        a = W(a)*a % p;
    }
    return s == 1;
}

int main() {
    std::vector<U> candidates;
    U p = N;
    for (U pass = 0; pass < 64; ++pass) {
        do {++p;} while (!prime(p));
        assert(p < 2*N);
        // For dense passes mark squares by (j+1)^2 - j^2 = 2j+1.
        std::vector<bool> residues;
        if (pass < 5) {
            residues.resize(p);
            U q = 0;
            for (U j = 0; j <= (p-1)/2; ++j) {
                residues[q] = true;
                q += 2*j+1;
                if (q >= p) q -= p;
            }
        }
        auto test = [&](U f) {
            U a = f+1 == p ? 0 : f+1;
            return residues.empty() ? square(a,p) : residues[a];
        };
        // f stores 8*i! mod p. Never construct a large factorial.
        U f = 8;
        if (!pass) {
            candidates.reserve(N/2 + 100000);
            if (test(f)) candidates.push_back(0);
            for (U i = 1; i <= N; ++i) {
                f = W(f)*i % p;
                if (test(f)) candidates.push_back(i);
            }
        } else {
            U i = 0, used = 0;
            for (U n : candidates) {
                while (i < n) f = W(f)*(++i) % p;
                if (test(f)) candidates[used++] = n;
            }
            candidates.resize(used);
        }
        std::cout << p << ' ' << candidates.size() << '\n';
        if (candidates.size() == 4) break;
    }
    if (candidates != std::vector<U>{0,1,3,5}) return 1;
    std::cout << "Remaining indices 0 1 3 5\n";
}
