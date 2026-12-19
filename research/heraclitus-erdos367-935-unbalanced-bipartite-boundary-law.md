# The unbalanced bipartite powerful-part boundary law

Fix two sets L,R of distinct integer offsets, with 1≤r=|L|<s=|R|. At site i let B_i=B₂(n+i), retaining the full powers of primes of valuation at least two. Require B_i B_j≥T at every edge of the complete bipartite graph. Let M=min_(j in R) B_j. This event is precisely B_i≥T/M for every i in L.

The [general optimal-face law](https://github.com/eliottcassidy2000/math/blob/d8426e9931ab0e07f323417887aaf05d502e3a34/research/erdos367-935-fractional-cover-optimal-face-log-power.md) gives exponent r/2 and no logarithm. Its minimizing face forces every coordinate on R to zero, outside the [all-positive face formula](https://github.com/eliottcassidy2000/math/blob/438bc54eed948eacf99e604f4b005aa61d2de915/research/littlewood-powerful-window-positive-optimal-face-log-tail.md). Here the forced-zero shore is not discarded: it has a nontrivial integer-valued limiting law.

Use the usual independent Haar addresses by prime. Write E_L(p) and E_R(p) for the sums of the retained valuations on each side. Define the star law by tilting the address at p by p^(E_L(p)/2), normalized. Set

    J = ∏_p (1−1/p)^r E[p^(E_L(p)/2)].

**Theorem.** Natural density of all edges passing is asymptotic to

    T^(−r/2) J E_*[M^(r/2)].

Conditional on passing, the full integer vector (B_j)_(j in R) converges in total variation to the star-law vector biased by M^(r/2). Independently of that vector in the limit, the r variables log(B_i M/T) for i in L converge to independent rate-1/2 exponentials. In particular no value on the larger shore has positive log share in the limit. The edge log overshoots are then obtained by adding log(B_j/M) to the excess at the smaller-shore endpoint.

For K_(2,3), this gives exponent 1 with **no** log, and a positive limiting probability that all three larger-shore B_j are exactly 1: three distinct offsets cannot cover every residue modulo any p², and the probability of a nontrivial mark at a large prime remains O(p^-2) under the star law. Thus all three edges from any given left endpoint can agree exactly. This distinguishes the pinned boundary from the uniform shore split in [K_(3,3)](https://github.com/eliottcassidy2000/math/blob/0aa76e5309d5acf87ea0481d9321d3830bfe7551/research/cauchy-powerful-parts-complete-graph-and-bipartite-contrast.md).


The concurrent [Littlewood boundary-face theorem](https://github.com/eliottcassidy2000/math/blob/5cd54693ea3385c403a5d7b8c4a6888a5763ce2e/research/littlewood-powerful-window-boundary-face-tilted-constant.md) and [Shannon's mixed-layer theorem](https://github.com/eliottcassidy2000/math/blob/307d8190d50653ac2e0690e879d6f61e105a9369/research/erdos367-935-general-cover-face-limit-and-leading-constant.md) handle the general leading constant. The graph-specific refinement here is the explicit larger-shore minimum tail, its balance singularity, and the independent smaller-shore excess laws.

## Proof of the constant and marked boundary

On the full vector law, remove one square carrier from each i in L and none from R. The removed factor at p in coordinate i is δ_1−p^(-2)δ_(p²). The resulting signed Euler correction H on vectors (a_i;b_j) is absolutely summable in the weight

    (∏_(i in L) a_i^(1/2)) (∏_(j in R) b_j^(r/(2s))).

For p larger than the offset diameter, only one site can have a positive retained valuation. For L the leading exponent-two term of weighted size 1/p cancels, leaving O(p^-3/2) and cross products O(p^-2). For R the exponent-two term is already O(p^(-2+r/s)), summable because r<s. At the finitely many small primes, once one valuation is deep all the others are bounded, and each coordinate's exponent in the weight is less than 1. Thus the weighted absolute product converges. The Haar model itself gives natural densities by finite CRT followed by the summable square-divisibility tail.

Restore one independent square carrier per left site, with mass m^(-2) at m². Its tail C(x)=Σ_(m²≥x)m^(-2) satisfies C(x)~x^(-1/2) and C(x)≪x^(-1/2) for all x>0 (use the total mass when x<1). Given a correction atom (a;b), the right vector is b and left carrier thresholds are T/[a_i min_j b_j]. After multiplying by T^(r/2) the product tends to
    
    (min_j b_j)^(r/2) ∏ a_i^(1/2)

and is dominated by the displayed absolute weight, since min_j b_j≤(∏ b_j)^(1/s). The same holds with thresholds multiplied by e^y_i, y_i≥0, with the extra factor exp(−Σ y_i/2). Thus dominated convergence gives both the limiting measure on the integer vector in ℓ¹ (hence total variation after normalization), and the independent left excess laws. Evaluating the correction's left coordinate with weight ∏a_i^(1/2) multiplies the local pushforward of the tilted right law by (1−1/p)^r E[p^(E_L/2)]. The product of those multipliers is J>0, proving the formula.

## What becomes singular at balance

Under the star law the minimum of the larger side itself has tail

    Pr_*(M≥z) ~ C_R z^(−s/2),

    C_R = ∏_p (1−1/p)^s E[p^((E_L+E_R)/2)] / E[p^(E_L/2)].

Indeed, at large p a right exponent a≥2 has tilted probability (1−1/p)p^(−a)/E[p^(E_L/2)]; the denominator is 1+O(1/p). Removing the s right-square carriers now gives an absolutely summable correction weighted by all their square roots. Apply the product of one-coordinate carrier tails at the same z to obtain the constant. Under the additional boundary bias by M^(r/2) the right minimum instead has tail

    [s C_R / ((s−r) E_*[M^(r/2)])] · z^(−(s−r)/2),

by partial summation. At r=s the required moment sits exactly at its logarithmic divergence, explaining why the larger-shore boundary law cannot simply be used at balance. In the balanced graph the logarithm comes from the continuous split rather than a normalizable integer boundary law. These are fixed-pattern density results, not pointwise upper bounds for #367 or #935.
