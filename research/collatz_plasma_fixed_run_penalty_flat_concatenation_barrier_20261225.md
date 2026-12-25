# Flat-profile concatenation: a barrier to every fixed-run penalty in the local alphabet

The [aligned future-run distance](https://github.com/eliottcassidy2000/math/commit/a2b7168f3cd4e01d0aecf8cbea381b4e4fbb2ca8) legitimately charges any fixed number R of disjoint aligned parity runs before applying the Plasma projection moment. It suppresses the [odd two-step coalescence alias](https://github.com/eliottcassidy2000/math/commit/2c93d0971941ee8088f2df58305c6467588c96df). Nevertheless this particular *fixed-R* remedy cannot improve the asymptotic local alphabet exponent on the flat-profile stratum. A carry-controlled concatenation can break all very long runs without exponential loss in the overlap moment.

This is a negative result for a local alphabet bound, not for the actual retained family. In particular it is not a claim that independently concatenated parity blocks can be realized by long positive non-repeating trajectories.

## Set-up

For length L, tolerance ε>0 and integer q, let S(L,q,ε) be parity words w with q ones satisfying
    |θ J_t(w)−t| ≤ ε L for every 0≤t≤L,
where θ=log_2 3. Each corresponds to exactly one residue y(w) mod 2^L. For fixed q, define Γ(h)=# ordered pairs of these words with residue difference h, and A_j(L,q,ε)=sum_h Γ(h)^j. (If each pair has weight z^(2q), the result is multiplied by z^(2qj).)

Let C_R(w,w') be the total length of the R largest disjoint aligned matching runs: matching consecutive parity bits with equal cumulative counts at their entrance. Fewer than R runs are allowed. Set
    Γ_η(h)=sum_{w,w' with diff h} 2^(−η C_R(w,w')),
    A_j^η=sum_h Γ_η(h)^j.
We use fixed integers j,R≥1 and fixed η≥0. Define the flat local exponent by first taking limsup as L→∞ of (1/L)log_2 of the **maximum over q** of A_j(L,q,ε), then taking ε↓0. Define the penalized exponent analogously.

## Theorem

The unpenalized and R-run-penalized flat local exponents are equal for all fixed j,R,η. The result holds also with pair weight z^(2q) for fixed z>0. Thus after paying the positive global prefactor in the weighted projection, a fixed-run local-moment penalty alone cannot improve the flat exponent for the complete flat parity alphabet. The true physical family could have extra restrictions beyond this alphabet.

## Proof

**1. Exact carry refinement costs only O(ε L) bits.**

On a parity word w of length L and q odds, the affine map is
    T^L(y)=(3^q y+C(w))/2^L,
where C(w) is a nonnegative integer. Divide by the multiplier 3^q/2^L: its normalized increment is C(w)/3^q=sum_{odd t<L}1/(3L_t) with L_t=3^(J_t)/2^t. The flat condition implies
    0≤C(w)≤3^q L 2^(ε L)≤L 2^((1+2ε)L).
The last inequality uses θq≤(1+ε)L. At fixed residue difference h, the exact signed integer delta C(w)−C(w') is congruent to −3^q h mod 2^L, because both images are interpreted through the parity inverse. Thus at most O(L 2^(2ε L)) distinct exact deltas occur above one h.

Let R(d) count pairs with exact delta d. Cauchy/Holder within each residue fiber gives
    sum_d R(d)^j ≥ A_j(L,q,ε) · (O(L 2^(2ε L)))^(1−j).
This step retains the actual affine carry, rather than treating the residues of independent blocks as automatically composable.

**2. Concatenate blocks with literal two-step separators.**

Fix N>R, independent of L. Choose N ordered word pairs independently from the above alphabet. Form two long words by concatenating their respective streams with separator 01 in the first and 10 in the second between consecutive blocks. Thus both full words have B=NL+2(N−1) steps and Q=Nq+(N−1) odd steps. Both streams are near-flat with tolerance at most ε+O_N(1/B): the accumulated drift of at most N blocks is bounded by εNL plus O(N), and the separators cost only constant drift.

Each separator consists of two mismatching bits. No matching run, aligned or otherwise, crosses a separator. Hence C_R≤RL (even if several of the R runs are in the same block). Every ordered block-pair sequence produces a distinct ordered pair of full words.

For each block exact delta d_i fixed, the full affine offset difference is determined by the d_i and the fixed separators: when concatenating blocks, the affine composition uses only their lengths, counts and offsets; the difference uses the same multipliers on both streams because counts agree. In particular the full residue difference is determined. Distinct delta sequences may lead to the same full difference, but merging their nonnegative pair counts only increases the jth moment. Consequently
    A_j^η(B,Q,ε+o(1))
      ≥ 2^(−jη R L) (sum_d R(d)^j)^N
      ≥ 2^(−jη R L−2N(j−1)εL−O_N(log L)) A_j(L,q,ε)^N.

For z-weighted moments multiply by z^(2j(N−1)) from the separators; this is a constant for fixed N and does not affect the normalized exponent.

**3. Pass to the correct limits.**

Take q maximizing the right moment at each L and a limsup subsequence; the full length B→∞ along this subsequence and its tolerated flatness can be bounded by 2ε for sufficiently large L. Divide logs by B, then let L→∞, ε↓0. The penalized flat exponent is at least the unpenalized one minus jηR/N. Finally let the fixed N→∞. The reverse inequality is pointwise, since the penalty can only decrease weights. This proves equality.

## Interpretation and next decisive target

The terminal-only common suffix can be broken by one boundary mismatch; the fixed-R strongest-run observer can be broken by arbitrarily many **fixed** interior delimiters. The crucial extra ingredient for concatenation is that on flat words the exact affine carry above a residue difference has only 2^(o(L)) possibilities, in the limiting tolerance sense. Thus the local alphabet's exponential overlap need not come from a single long synchronized piece.

A repair must exploit actual physical admissibility across these separators, or obtain a growing-run / aggregate aligned-time constraint by a genuinely different argument. The existing fixed-dimension Subspace Theorem does not justify letting the number of chosen runs be comparable with B. A conditional barrier at fixed q_B=round(B/θ) is not asserted; here q is maximized subject to flatness, matching the source's q/B→1/θ regime.

## Cross-links

[Near-minimum additive energy](https://github.com/eliottcassidy2000/math/commit/50d80454cb2d7c76a74b7704d7f637ad17942af2) bounds actual representation fibers via the same normalized affine offsets. [Weighted precision distance](https://github.com/eliottcassidy2000/math/commit/3d6fea35938eba9784c70b68f808566c04bb462a) and [aligned future runs](https://github.com/eliottcassidy2000/math/commit/a2b7168f3cd4e01d0aecf8cbea381b4e4fbb2ca8) are valid constraints on retained path pairs; this barrier concerns their relaxation to a complete local word alphabet. The distinction is exactly the [source's marked increment and projection count](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex). No claim about Collatz convergence or a stronger sparse exponent.
