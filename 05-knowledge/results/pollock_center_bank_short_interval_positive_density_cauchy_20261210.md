# Positive Pollock density in every interval longer than X^(2/3+ε)

December 10, 2026. This is a short-interval extension of [the two-center overlap sieve](pollock_prime_center_bank_positive_density_cauchy_20261210.md). It reaches intervals much shorter than [X,2X] by selecting fewer singleton indices and more centers. It is not a pointwise result.

Fix 0<ε<1/3. For every sufficiently large X and every length X^(2/3+ε)≤L≤X, at least c_ε L integers in [X,X+L] are sums of five nonnegative tetrahedral numbers with both symmetric pairs sharing a positive center. The center can be chosen from any bank of K≍(X/L)^(2/3)√log X distinct primes of size comparable to L^(1/3), with the specific range and an admissible K below.

## Construct the sets inside the interval

As usual T(x)=(x³−x)/6 for x≥1. Set

    Y=floor(L^(1/3)/100),     J=floor(L/(100 X^(2/3))).

Then J≤Y for L≤X, and J≫X^ε. Let c₀ be the first positive integer with T(c₀)≥X. For each prime a in [Y,2Y], restrict singletons to c₀≤c<c₀+J and represent

    N=T(c)+4T(a)+a s,       s=u²+v²≤(a−1)².

All five indices are positive. Uniformly over the allowed inputs, T(c)−X≤O(X^(2/3))+J·X^(2/3)·O(1)<L/4 for large X: c₀~(6X)^(1/3), and c differs from c₀ by at most X^(1/3)/100. Also 4T(a)+a s≤(5/3)(2Y)³<L/4. Hence all constructed N lie in the stated interval.

Choose one c per distinct T(c) mod a. There are between J/3 and J such choices: the J consecutive inputs are distinct mod a and the cubic has fibers of size at most three. Distinct choices give disjoint progressions of N modulo a. By the Landau sum-of-two-squares estimate used in [the one-center bound](pollock_equal_pair_center_integer_capacity_cauchy_20261210.md), the resulting set E_a has size ≍ JY²/√log Y, uniformly in the prime a.

## Pair overlaps on the shorter singleton intervals

For distinct a,b and fixed c,d in the singleton window, the CRT class yields the same pair of linear forms as in the dyadic proof, now on an interval of length O(L/Y²)=O(Y). Its determinant is Δ=4T(b)−4T(a)+T(d)−T(c), with |Δ|=O(L). For Δ≠0, the valuation-one upper sieve at primes 7≤r≤Y^(1/10), r≡3 mod4, bounds the overlap for this c,d by

    O(Y W(Δ)/log Y + Y^(3/10)),    W(Δ)=∏_(r|Δ, r≥7)(1+4/r).

To average W, use primes up to (log J)/4 rather than (log Y)/4 in the small-divisor expansion. The product of these primes is ≤J for large X. For each resulting squarefree m≤J and fixed c, the cubic congruence m|Δ has at most 3^ω(m) roots mod m. Thus there are O(J·3^ω(m)/m) eligible d in the window. The convergent product ∑_(m squarefree)12^ω(m)/m² bounds the small-prime average uniformly. The factors at larger r contribute O_ε(1) because

    ∑_(r|Δ, r>(log J)/4) 1/r ≪ log L / (log J · log log J) = O_ε(1).

Hence ∑_(c,d: Δ≠0)W(Δ)≪_ε J². When Δ=0, there is at most one d per c, so its total is O(JY), absorbed since J≫log Y. We obtain

    |E_a ∩ E_b| ≪_ε J²Y/log Y.

No lower-bound sieve or assertion of independence of the two families is used.

## Choose the bank

Set K=ceil(Y√log Y/J). Since J≫X^ε and the prime number theorem gives ≍Y/log Y centers, any bank of this size exists for sufficiently large X. Here K≍(X/L)^(2/3)√log X. The first moment of the number of selected sets containing a target is ≍ KJY²/√log Y ≍Y³. Its second moment is O_ε(KJY²/√log Y + K²J²Y/log Y)=O_ε(Y³). Therefore their union has size ≫_ε Y³ ≍ L, by Cauchy–Schwarz.

The exponent 2/3 here comes from the singleton coordinate's natural cubic step near X, which is of order X^(2/3). The proof needs many consecutive singleton indices to average determinant losses; it does not reach that limiting scale or show full coverage at any scale.
