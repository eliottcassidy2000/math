# Logarithmic dyadic influence gives an explicit non-dyadic Gilbreath run cutoff

Extend [Gauss's finite-cap near-period theorem](https://github.com/eliottcassidy2000/math/blob/deeedc83bbdbb52ad640e0a6554de02faf79c8f9/research/gauss-gilbreath-finite-cap-dyadic-near-period-markov-gap.md) and [Euclid's sparse shifted-binomial path representation](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md). We replace the search for one unconstrained dyadic gap by a simultaneous sum-of-influences bound. This yields an explicit run length exponential in the number R of charged masks (rather than a qualitative fixed-cap cutoff). All statements are about certified binary lanes, not prime-gap distributions.

## One shifted mask has bounded total dyadic disagreement on every window

Let b(i)=binom(i-h,k) mod2, the shifted Lucas mask. On an integer interval I of length L>=2, define

    V_j(b;I)=# {i: i,i+2^j in I, b(i)!=b(i+2^j)},
    J=floor(log2 L), P=2^J.

We claim

    sum_(0<=j<J) V_j(b;I) <= 8L,

uniformly in h,k and I.

Partition the shifted indices i−h into aligned blocks of length P. At most three such blocks meet I, since P<=L<2P. For any step 2^j, at most two internal block boundaries can be crossed, each accounting for at most 2^j positions. Sum over j: boundary disagreements cost at most 2(P−1)<=2L.

Within any block the higher constrained bits are constant; the mask is either zero or its cyclic restriction to the J lower bits is f(x)=1[all c specified bit positions are one]. Across a cyclic shift 2^j, uniform x has mismatch probability twice P(f(x)=1,f(x+2^j)=0). If no constrained position lies at or above j, this probability is zero. Otherwise let s be the first such position. The change can occur only if the addition carries through the s−j unconstrained positions, all of which must be one. Given f(x)=1 these positions are independent fair bits. Hence the probability is at most

    2^(1−c) 2^(-(s−j)).

Summing over j and grouping by s gives at most 2^(2−c)c <=2 (for c>=1; c=0 is constant). Thus the unrestricted full-block sum is at most 2P, bounding all same-block comparisons in the subwindow. At most three blocks contribute, giving <=6P. Adding the boundary term proves the claim.

For XOR of R masks, a disagreement between the sums requires a disagreement in at least one summand. Thus the total dyadic influence of any cap-M surviving tape satisfies

    sum_(j<J) V_j <=8RL, R=M−2.

This bound keeps the original shifted marks and the actual window; no averaging over mask shifts or input position is assumed.

## Explicit forbidden non-dyadic period length

Suppose I is an exact piece of a fixed periodic binary word of least period p not a power of two. Every dyadic shift is a non-period and has at least two disagreements per period (the Hamming mismatch of a word with its cyclic shift is even and nonzero). For j<J the comparison overlap has length at least L/2. For L>=4p, even weakening to one disagreement per full period gives V_j>=L/(4p). Hence J<=32pR and

    L < 2^(32 p R+1)   whenever L>=4p.

For 001 the cyclic relative Hamming discrepancy is exactly 2/3 under all dyadic shifts. Keeping the full overlap lengths gives the sharper

    sum V_j >= (2/3)((J−1)L)−2J.

Combining with 8RL, for L>=6J yields J<=24R+2 (a convenient loose bound; the leading coefficient approaches 12 when L is large). Thus its surviving interior runs cannot have more than exponentially many symbols in M.

## An explicit finite-cap Markov rate gap

For an irreducible finite-state Markov source with a unique maximizing cycle of mean ρ and nondyadic least bit period p, let ρ_2<ρ be the next highest simple-cycle mean. The bound above limits consecutive maximizing-cycle transitions to L_0= max(4p,2^(32p(M−2)+1)) plus a bounded context length. Consequently at least 1/(L_0+O(1)) of transitions are outside that cycle, up to a bounded error. In the standard simple-cycle decomposition of a path, those transitions must lie in nonmaximal cycles except for a bounded residual path. The polynomial count of bounded-cap accepted words is unchanged. Therefore the survival limsup per step is at most

    ρ exp(−log(ρ/ρ_2)/(L_0+O(1))).

This is explicit, though not claimed sharp as M grows. It complements the archive's dyadic approximation witnesses rather than asserting a matching inverse-M lower gap. The structural operation is a sum of dyadic comparisons, exactly as in the marked half-grid tree: a single mask has a bounded budget over all scales, while a nondyadic periodic rail spends at every scale.
