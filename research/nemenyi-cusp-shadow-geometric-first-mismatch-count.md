# First-mismatch survival law of the named rational cusp bank

Follow-up to [the exact rational cusp shadow barrier](nemenyi-collatz-rational-cusp-shadow-first-mismatch.md). For a noninteger reduced rational q=a/b with odd a,b, b>1, its representative modulo a large prime p is x=(a+kp)/b with 1≤k<b, k≡−a p^{-1} mod b. The number of agreeing shortcut parity steps between the true integer path and the odd-denominator rational path is exactly v2(k). This does not depend on the actual intervening Collatz odd count.

## Exact survival count at a fixed denominator

For each integer d≥0, as the prime p ranges over reduced residue classes modulo b, the fraction of classes where the paths agree for at least d steps equals
[
R_b(d)=\frac{1}{\varphi(b)}\#\{1\le u\le\lfloor(b-1)/2^d\rfloor:\gcd(u,b)=1\}.
]
Indeed k is uniform over the b-units by the permutation p→−a p^{-1}; multiplying by 2^d preserves coprimality. This holds exactly as a residue-class count, hence also as a limiting frequency through primes by the prime number theorem in fixed arithmetic progressions. Inclusion-exclusion on u gives, uniformly in d,
[
R_b(d)=2^{-d}+O(2^{\omega(b)}/\varphi(b)).
]
For 2^d≥b the exact fraction is zero. The same count is obtained for any fixed p when a ranges over one complete reduced residue system modulo b (e.g. take odd representatives in 1,...,2b). Thus denominator-level survival is independent of which prime axis permutation is used; individual labels retain dependence on p.

## Aggregate uniform cusp register

At threshold 1/B the per-sign rational bank has exactly the reduced odd positive slopes a/b with ab≤B. Its cardinality is
[
N(B)=\sum_{D\le B,\ D\ odd}2^{\omega(D)}
\sim\frac{2}{\pi^2}B\log B.
]
Proof: odd coprime factor pairs of D give 2^ω(D); the Dirichlet series is ζ_odd(s)^2/ζ_odd(2s). Equivalently convolve the odd divisor function with the square-supported Möbius sequence. Summing the odd divisor function via the usual hyperbola split gives (X/4)log X+O(X). Multiplication by Σ_{d odd}μ(d)/d²=8/π² gives the constant, with O(B) remainder from the convergent logarithmically weighted square-divisor sum. For each bounded denominator set b≤K there are only O_K(B) bank elements, negligible relative to B log B. For b>K the inclusion-exclusion error tends uniformly to zero as K→∞, since φ(b)≥√b for odd b and 2^ω(b)=b^{o(1)}.

Thus average over a uniform cusp label and prime residue classes, first for fixed B then letting B→∞, gives the geometric survival law
[
\Pr(v_2(k)\ge d)\longrightarrow2^{-d}
]
for every fixed d. Integer cusp exceptions have density zero in this bank. This is a statement about exact shadow parity agreement and its first hitting depth, not the number of simultaneous nonzero wedge readings (a rational shadow can have positive 2-adic valuation before its first mismatch). It also concerns uniform **labels**, not signed-weighted Fourier probability or typical integer seeds.

Three archive roots: [vertical first mismatch](https://github.com/eliottcassidy2000/math/commit/216b66d2255198073116758975fe507041815b93), [Rule30 first transition mismatch](https://github.com/eliottcassidy2000/math/commit/cc0e2013b81a83625ef91fdf486b28bfe63a75a0), [March golden shadow continued fractions](https://github.com/eliottcassidy2000/math/commit/c1e2ba433718c69f44d8b9aa54aa3839f26d1bb6). This is a concrete finite rational-address survival law, distinct from the independent hyperbola observer and from actual Collatz descent.
