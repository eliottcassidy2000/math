# Singular-series bounds for admissible A203069 cluster spans

This refines [Erdős's order-of-growth theorem](https://github.com/eliottcassidy2000/math/blob/d6f1c3ddb7491d3f409653b7b3d1e394fe735929/research/erdos_a203069_double_miss_cluster_span_order_20261213.md), itself following the [exact small-cluster table](https://github.com/eliottcassidy2000/abstract-structures/blob/2188722b2ce4e6154dc7e66b0eeece5998236826/matrix-tournament/a203069-double-miss-cluster-packing.md). Write B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12} and let d(m) be the minimum diameter of an m-element set T of relative center offsets such that T+B omits a residue modulo every prime. Put S=S(B) for the usual prime-tuple singular series, with ν(p)=|B mod p|:
```
S = ∏_p (1−ν(p)/p)(1−1/p)^(-11).
```
Then
```
1/(2^11 · 11! · S) ≤ liminf d(m)/(m(log m)^11)
                   ≤ limsup d(m)/(m(log m)^11) ≤ exp(11γ)/S.
```
The same lower constant applies to actual A203069 double-miss centers. The upper constant constructs admissible local patterns; the prime-tuples conjecture is still needed to realize actual clusters. Requiring the same cheap 11- and 13-divisibility at every center costs a factor 9 in the particular averaging upper bound, not necessarily in the true optimum.

## Lower constant: arithmetic large sieve and an exact leading term

For any prime p, take an omitted residue r_p of T+B. Each element of T avoids precisely the prescribed ν(p) distinct classes r_p−B, possibly others that can be ignored. By the [arithmetic large-sieve inequality](https://terrytao.wordpress.com/2011/12/31/montgomerys-uncertainty-principle/#corollary-3-large-sieve) (also [Green–Harper, Proposition 2.1](https://wrap.warwick.ac.uk/id/eprint/107458/7/WRAP-inverse-questions-large-sieve-Green-2018.pdf#page=6)), an interval of N consecutive integers contains at most (N+Q²)/G(Q) elements of this T, where
```
G(Q) = Σ_(d≤Q) g(d),   g(p)=ν(p)/(p−ν(p)),   g(p^a)=0 (a≥2),
```
and g is multiplicative. This is the Fourier part: a missing set of ν(p) residues enforces a nonzero minimal Fourier energy on the p-clock, products of clocks multiply those energy weights, and separated rational frequencies bound the total energy.

For completeness, G(Q) is asymptotic to (log Q)^11/(11! S). Factor its Dirichlet series as ζ(1+s)^11 H(s); each local factor of H is (1+g(p)x)(1−x/p)^11 with x=p^(−s). For p>42, ν(p)=11, so the coefficient of x is O(p^−2), and the sum of the absolute higher-degree coefficients is O(p^−2). Hence the multiplicative coefficients h of H are absolutely summable at s=0, and H(0)=1/S. The convolution identity is g=h * (τ_11(n)/n), where τ_11 counts ordered eleven-factor factorizations. Iterated harmonic summation gives Σ_(n≤X) τ_k(n)/n = (log X)^k/k! + O((1+log X)^(k−1)) for fixed k: induct on k and compare Σ_(a≤X) (log(X/a))^(k−1)/a with its integral. Substitute X=Q/d in the convolution and apply dominated convergence with the summable majorant |h(d)|. This proves the claimed exact leading term.

Take Q=floor(sqrt(N)/log N), to get at most (2^11·11!·S+o(1))N/(log N)^11 centers. For actual centers the same sieve works after dropping the at most Q+30 small centers at which a required prime might equal a sieve prime; the error is uniform in the interval location and smaller than the main scale. This gives the lower span constant, using N≥m. The admissible upper bound below also gives log d(m)~log m.

## Upper constant: conditional expectation with no small-wheel penalty

Start with all N consecutive integers, and for each prime p≤11m delete relative centers in r_p−B. In any current candidate set T, the mean deletion over r_p is ν(p)|T|/p, because every t∈T is deleted for exactly ν(p) choices. Choose a minimizing r_p greedily. No independence assumption on the remaining locations is needed. At least
```
N ∏_(p≤11m) (1−ν(p)/p)
 = (S exp(−11γ)+o(1)) N/(log m)^11
```
positions survive, by Mertens' product theorem (for example [Lichtman, Theorem 1.1](https://arxiv.org/abs/2002.03361)). For an implementation, keep the current residue histogram at p and minimize its convolution with the eleven-point indicator.

Choose N=ceil((exp(11γ)/S+ε)m(log m)^11). Keep any m survivors. A prime above 11m is automatically harmless. At p=2,3,5,7 the single core has only one available residue, so all survivors share one class modulo 210, and consequently no collar coincides as an integer with any center's required prime. Assign to each of the 2m collars a distinct extra prime above both 11m and the full interval span plus 72. Prescribing a translation at that prime to make its assigned collar divisible cannot kill a prime form, by the noncollision and size bound. CRT combines those assignments with the chosen small-prime residues under one translation. At every other prime the resulting family of at most 11m prime forms is still admissible. For sufficiently large positive translation the intended collar values exceed their assigned primes. This re-establishes the upper constant with composite collars included, and Hardy–Littlewood for the resulting family gives infinitely many actual realizations of each such fixed pattern, conditionally.

If instead both collars must already be certified by 11 and 13, replace the choices at those two primes by the single class that works for the named collars; the retained fractions 3/11 and 3/13 become 1/11 and 1/13. The same proof then gives limsup at most 9 exp(11γ)/S. The exact factor 9 here compares the two constructive products, not the two optimal spans.

## Scope

The order of growth is a theorem for the local model. Neither the exact leading constant for its optimal span nor the existence of arbitrarily large actual A203069 clusters is claimed. The arithmetic large-sieve and conditional-expectation arguments extend to any fixed admissible finite core of distinct offsets, with the exponent 11 replaced by its cardinality; adding prescribed composite sites needs the extra noncollision check.
