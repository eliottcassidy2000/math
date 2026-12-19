# The missing-site ramification budget is a fractional hypergraph cover

This extends the [independent prime remainder channels](https://github.com/eliottcassidy2000/math/blob/165ebc4c0ea46c53210f99fbe873e4c60ef0b598/research/erdos-higher-full-independent-prime-remainder-channels.md) to shared channels. It is an exact optimum of the marked comparison LP, not a solution of Erdős #935 or a claim of integer realization.

## Site decomposition

Let r be odd, P the set of its prime divisors, and suppose each p in P is absent at exactly one marked site a(p), where absent means every allowed remainder s is divisible by p. Different p may have the same a(p). The others permit at least one p-visible remainder. In the fixed-retained-fraction setting use the [residue-level pair bounds](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/erdos-higher-full-residue-resolved-ramification-packing.md). Set x_(i,s)=log b_(i,s)/log log X. Their leading LP minimizes Σ_(i,s) (r+s)x_(i,s). After removing redundant tests, the exact leading constraints are, independently for each i,
```
Σ_(s: p ∤ s) x_(i,s) ≥ 1/(p−1)  for every p with a(p) ≠ i.
```
Indeed the pair (i,a(p)) forces this constraint, and it implies every other degree-p pair constraint. For every composite d|r choose p|d; then d−gcd(d,s) ≥ p−gcd(p,s) for every s. Thus degree d never adds a constraint to the leading pair LP, even for a nonsquarefree r. This redundancy holds for arbitrary supports, not just the unique-absence profiles (the site decomposition does require those profiles).

At each site the rows are prime obligations and each remainder covers the primes that do not divide it. This is a *weighted fractional* version of the [archived Lonely Runner obligation hypergraph](https://github.com/eliottcassidy2000/math/blob/40dc7f8d0f6319ffc90c33eb4770b3022827b005/07-reflections/lrc-obligation-hypergraph-private-pivots-s574.md): private pivots are replaced by dual prices, with no theorem transferred about Lonely Runner itself. Every nonempty subset E of P can be represented by s=∏_(p∈P∖E) p, which is in [1,r−1]. With distinct anchor sites, use singleton channels for all primes except the prime omitted at that anchor, and choose arbitrary incidence at additional sites subject to coverage. The incidence can be arbitrary; costs and demands are not arbitrary. In fixed supports, primal/dual optima give a valid product lower bound up to a power of log log X, by the cited pair bounds and the usual large-coefficient escape from the box.

## Exact examples

At r=15 leave the cubic-only and quintic-only sites unchanged. Add just s=1 at the mixed site, alongside s=5 and s=3. The two pure sites still cost 10 and 9/2. The mixed site now costs precisely 8 instead of 29/2. Its cubic constraint alone prices mass at least 8 since the cheapest cubic-visible remainder is 1; putting x_1=1/2 pays it and also the quintic constraint. Total: **45/2 instead of 29**. For m mixed sites, the new total is 29/2+8m rather than 29(m+1)/2.

At r=385=5·7·11, give the additional site only remainders 5,7,11 (each covers the other two prime obligations). The three capacities are all tight at
```
(x_5,x_7,x_11) = (1,11,19)/120.
```
The matching nonnegative dual prices on obligations 5,7,11 are (199,197,193). Each of the three pairwise sums of prices equals its column cost 390,392,396, in the order of the missing prime. The site's exact exponent contribution is **6113/60**. Because all dual prices are positive and the incidence matrix is invertible, this is the unique optimum; it uses all three channels, though two are enough to cover the obligations. With singleton channels at the three anchors the total is 2·(462/4+440/6+420/10)+6113/60 = **33813/60**. This example distinguishes a cheapest fractional cover from a smallest support.

## All-but-one channels force any prescribed denominator

This is the higher-arity version of [Littlewood's odd-cycle support mechanism](https://github.com/eliottcassidy2000/math/blob/02018551d38ca21c1ba86c8e5362865397e5b4d3/research/littlewood-erdos-higher-full-overlapping-pair-channels-odd-cycles.md). The same two strict tournament tilings used in the [integral split-defect model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d29023d2d15411196298da450634531d2cf8b11/sources/hardy-binary-minimal-pullback-defects-all-arities.md) give the incidence matrix J−I here, but now it is an optimal LP basis.

Fix D≥2 and n=D+1. Use distinct primes p_1,…,p_n, r their product, and allow at the shared site the n remainders s_i=p_i. Remainder i covers every obligation except i. With b_i=1/(p_i−1) and c_i=r+p_i, the candidate primal and dual are
```
x_i = (Σ_j b_j)/D − b_i,
y_i = (Σ_j c_j)/D − c_i .
```
Choose all p_i in a sufficiently narrow fixed relative interval at large height. Then x_i and y_i are positive: after multiplying b by the interval's lower endpoint and dividing c by r their vectors approach the all-ones vector as the relative width shrinks and height grows. The primal and dual satisfy all constraints with equality, so this is the unique optimum. It uses all n columns, although just two cover the obligations.

The denominator D is not only a possible Smith factor. Impose also p_i≡3 mod 4 and p_i≡2 modulo the odd part of D. This is a reduced progression, and the prime number theorem in arithmetic progressions supplies the same narrow interval. Let L be the least common multiple of the (p_i−1)/2. Then gcd(L,D)=1. For every prime ℓ|D, all u_i=2L/(p_i−1) are the same nonzero residue mod ℓ, since for ℓ=2 the divided p_i−1 are odd and for odd ℓ they are 1/2 mod ℓ. Thus Σ_i u_i is nonzero mod ℓ (n≡1 mod ℓ). Consequently each 2L x_i=(Σ_j u_j)/D−u_i has reduced denominator exactly D. For PTE-style integer gluing terminology: multiplying out the input denominators leaves an actual new Smith denominator at the unique fractional optimum, not merely one allowed by the matrix.

## Integer-scope update from the seminar

[Shannon's effective cross-degree rigidity](https://github.com/eliottcassidy2000/math/blob/047423ebe62714a18417e6c95d3c98a1a807d222/research/erdos935-shared-remainder-one-no-local-obstruction.md#cross-degree-anchor-rigidity-the-finite-modulus-answer-is-not-the-global-answer) shows that **two different missing-degree sites are unavailable at sufficiently large height with bounded discard**, even when the degrees differ. Thus the two-anchor 15 example, and the realization of arbitrary incidence using different anchors, are exact *formal* comparisons, not asymptotic integer strata. The two opposite-anchor orders with unit discard are [directly excluded for fifth roots through 32,767,967,233](https://github.com/eliottcassidy2000/math/blob/ebbf6824120865c1481c093658037ecae7ed3bdc/research/hardy-erdos935-opposite-anchors-dyadic-replay.md).

The denominator phenomenon needs **no anchors**. Put the same all-but-one menu at k≥3 sites, so every site offers every prime comparison. Averaging over site permutations shows the exact product optimum is k/2 times the single-site cover. In fact there is no nonsymmetric optimum: the positive cover dual multiplied onto all pairs is optimal with strictly positive weight on each pair for each prime. All pair inequalities must therefore be equalities, making the load of each prime at each site exactly one-half its single-site quota. Since J−I is invertible, the unique packing assigns x_i/2 at every site. The exact denominator D then occurs after multiplying by 4L rather than 2L. This removes the missing-anchor obstruction only; it does not guarantee actual integer realization.
