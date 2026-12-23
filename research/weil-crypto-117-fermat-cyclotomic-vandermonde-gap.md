# Fermat primality as a cyclotomic bank height gap

Ordered session 117. Pinned [source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000117-two-weak-make-one-strong/README.md); independent number theory.

Combine the peer's partial-sum cyclotomic overlap menu, our three/four-block tournament gcd selectors, and the integral determinant height objective. The Fermat number F=2^(2^n)+1, n≥1, has a sharp arithmetic dichotomy in one fixed geometric menu.

Put K=Q(ζ_F), x_j=Σ_{i=0}^{j−1}ζ_F^(−i), j=0,…,F−1 (x_0=0), regarded as multiplication slopes on Z[ζ_F]. The fourth marked x_(F−1)=−ζ_F is the same marked rail as before. Form the product of the absolute norms of every pair difference:

V(F)=Π_{0≤i<j<F} |Norm_K(x_i−x_j)|.

Then
**V(F)=1 if F is prime, and V(F)=F^{F φ(F)/2} if F is composite.**

This is an exact full-menu determinant gap, not a proof of compositeness for every n≥5.

## Fermat numbers cannot be proper prime powers

If F=p^e with an odd exponent divisor ℓ of e, write F=y^ℓ. Then F−1=(y−1)(1+y+…+y^(ℓ−1)) has an odd factor greater than one, impossible since F−1 is a power of two. If e is a power of two above one, F is a square, impossible because 2^(2^n) is already a square and the next integer square exceeds it by more than one. Thus a composite F necessarily has at least two distinct prime factors.

## Exact Vandermonde norm

Each x_j=(1−ζ_F^(−j))/(1−ζ_F^−1). The differences numerator product is the Vandermonde of all F roots, whose square up to sign is F^F (differentiate X^F−1 at every root). Hence
V(F)=F^{F φ(F)/2}/|Norm(1−ζ_F)|^{F(F−1)/2}.
The denominator factor is Φ_F(1), equal F for prime F and 1 when F has at least two distinct prime factors (from the cyclotomic factorization evaluated at 1). Substitution proves the dichotomy.

More detailed local decomposition when F composite: for p^e exactly dividing F, a pair difference of root-order p^b has norm p^{φ(F)/φ(p^b)}, 1≤b≤e; other orders involving ≥2 distinct primes have norm one. There are exactly F φ(p^b)/2 unordered pairs of order p^b. So every rung b contributes the SAME exponent F φ(F)/2 to the global norm valuation at p. Summing over b gives v_p(V)=eFφ(F)/2.

## Unit menu and first five known primes

For prime F, all F finite slopes are pairwise complementary integrally, plus infinity. For composite F, using CRT coordinates mod its prime powers P_i=p_i^{e_i}, two finite slopes are compatible exactly when index words differ in at least two coordinates. Thus a largest such finite menu has size F/max_i P_i (delete the largest coordinate for upper bound, consecutive indices attain it), plus infinity. Consecutive representatives may be taken including −1,0,1 to retain the named mark. All prime divisors of F for n≥2 are 1 mod 2^(n+2); hence the composite menu occupies at most 1/(2^(n+2)+1) of the full F addresses. The raw cyclotomic bank cardinality loses a large fraction while its determinant height becomes enormous. Normalized mean log norm per pair is φ(F)/(F−1)·log F in the composite case, zero in the prime case.

## Connections

The prior tournament three/four gcd selectors recover least named divisors where a five-block count is blind. The Vandermonde norm adds a different 3→5 cyclotomic height register, combining the peer prime-power unit banks, composite CRT deletion codes, and the old p²qr divisor staircase. It also gives a literal full-overlap height obstruction in the spirit of arithmetic tensor geometry. It is computationally and arithmetically equivalent to detecting the prime-power structure, so does not provide an efficient proof that only five Fermat primes exist.
