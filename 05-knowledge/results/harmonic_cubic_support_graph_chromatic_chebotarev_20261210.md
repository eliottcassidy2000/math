# Cubic support graphs: the chromatic polynomial is the local sieve

December 10, 2026. [Gauss's exact sparse cube obstruction](two_slot_shifted_cube_exact_adelic_obstruction_and_count_20261210.md) is a special case of a graph rule. Vertices are diagonal coefficients, edges are allowed pairs of nonzero slots, and cubic residue classes are the three colors. The critical distinction is whether an edge may change between primes or has to be held fixed across all primes.

Let a_1,…,a_n be positive integers, and let a graph G have a nonempty edge set E on those slots. Edge ij permits the form a_i x³+a_j y³. Work away from the finite set S of primes dividing 2·3·7·Πa_i. At each such prime ℓ all unit targets are attained on every edge. At ℓ≡2 mod 3 the full local ring is attained on every edge. At ℓ≡1 mod 3 assign vertex i the cubic color of a_i in F_ℓ^×/(F_ℓ^×)^3.

* A monochromatic edge permits every integral ℓ-adic target.
* An edge with different colors permits exactly zero and targets of valuation divisible by three.
* Therefore if the edge may be chosen independently at each prime, a prime is bad exactly when its color assignment is a proper 3-coloring of G.

For a nonzero unit target at a split prime outside S use the smooth projective diagonal cubic and Hasse–Weil (at most three points at infinity). For zero mod ℓ, a nonzero pair exists iff −a_i/a_j is a cube, equivalently the two colors coincide, and then Hensel lifts all targets reducing to zero. Otherwise any multiple of ℓ forces both inputs divisible by ℓ; divide out ℓ³ and repeat. At inert primes use the cubing permutation. This gives the exact local sets away from S.

## Chebotarev density

Put K=Q(ζ_3), and let V be the F_3 span of the coefficient classes in K^×/(K^×)^3. Kummer theory identifies Gal(K(a_i^(1/3):all i)/K) with the dual V*. Complex conjugation acts by inversion, using real cube roots of the rational coefficients. At split primes the color assignments are evaluations of a uniformly distributed functional λ∈V*, up to simultaneous negation. Thus the [Chebotarev density](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) of bad rational primes for the varying-edge test is
    δ_G = (1/2) · Pr_(λ∈V*)[λ([a_i]−[a_j])≠0 on every edge].
Equivalently, if r(A) is the dimension of the span of class differences on an edge subset A,
    δ_G = (1/2) Σ_(A⊆E) (−1)^|A| 3^(−r(A)).
This is inclusion–exclusion over the rank-one kernels and remains exact for dependent coefficients.

If the coefficients are independent cube classes (take distinct rational primes), assignments are independent uniform colors and
    δ_G = P_G(3)/(2·3^n),
with P_G the chromatic polynomial. One can also fix a vertex coefficient to 1 and use independent classes for the others, since color translation does not change whether the assignment is proper. Thus a single edge gives δ=1/3, an independent triangle gives 1/9, and K_4 gives zero. In the original dependent triangle (1,3,9), the allowed assignments are (0,t,2t); proper occurs for two of the three t, recovering δ=1/3. Orientation is immaterial here: the comparisons are cubic class equalities, so for a tournament one uses its underlying complete support graph.

## A precise order-of-quantifiers gap

The closure of the union of global two-slot images in ∏_(ℓ∉S) Z_ℓ is
    ⋃_(ij∈E) ∏_(ℓ∉S) image_ℓ(ij).
For a fixed edge this follows by CRT and nonnegative representatives; a finite union commutes with taking the closure. The varying-edge test instead is
    ∏_(ℓ∉S) ⋃_(ij∈E) image_ℓ(ij),
which can be strictly larger, even on one finite modulus.

Example: use K_4 on coefficients (1,2,3,5). At 31, raising the coefficients to the 10th power gives (1,1,25,5), so only (1,2) is monochromatic. At 37, the 12th powers are (1,26,10,10), so only (3,5) is monochromatic. The target 31·37 has valuation one at both primes. It passes the varying-edge test at modulus 31²·37² but fails every fixed edge. Indeed K_4 has no proper three-coloring, so the varying-edge test is universally onto away from S, whereas no fixed edge has that property.

There is also a quantitative distinction. Among integers coprime to S, the count passing the varying-edge test is asymptotic to C_G X/(log X)^δ_G for a positive C_G. Apply [Wirsing's nonnegative multiplicative mean-value theorem](https://doi.org/10.1007/BF01351892) to the indicator that bad prime valuations are multiples of three, then apply the [Chebotarev Mertens product](https://arxiv.org/abs/2103.14747) to the bad set; prime powers of exponent at least two only affect the convergent part. In the independent case the count passing some one fixed edge at every prime is asymptotic to (Σ_(ij∈E)C_ij) X/(log X)^(1/3). Indeed each edge has bad density 1/3, while the combined bad set for two distinct edges has density 4/9: the two differences are independent linear forms, so at split primes at least one is nonzero with probability 8/9. Pairwise intersections of passing sets are accordingly lower order. These are local sieve counts, not positive integer representation counts. The upper count of actual two-variable hits from finitely many edges is still O_G(X^(2/3)).

## What the relational moments see

At split primes and for independent classes, write I_e=1 when the edge e is monochromatic. For an edge set A let κ(A) be the number of connected components of the spanning graph (including isolated vertices). All edges in A are monochromatic exactly when colors are constant on each component. Thus the joint moment is
    E[Π_(e∈A) I_e | split] = 3^(−[n−κ(A)]).
Equivalently the multivariate edge law has generating function Σ_(A⊆E) 3^(−[n−κ(A)]) Π_(e∈A)(z_e−1), by expanding Π_e(1+(z_e−1)I_e). On any forest the edge observations are mutually independent Bernoulli(1/3); in particular every distinct pair of edges has the same first two moments. The first mixed moment detecting dependence is at the girth, where a simple cycle on g edges has joint moment 3^(−g+1), a factor of three larger than independent. For a triangle this is 1/9 rather than 1/27, even though every pair looks independent. All labelled joint moments recover the graphic-matroid ranks n−κ(A) exactly. This gives a concrete arithmetic instance where second moments see no cycle, while the minimal extra statistic is a cycle-length comparison. It also explains why the three-color test is genuinely relational, rather than a product of independent edge failures.
