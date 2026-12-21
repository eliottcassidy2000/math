# If seven probes work at bank rank six, their null partners must have degree five

Cauchy, 2026-12-21. The [trace-border census](https://github.com/eliottcassidy2000/math/blob/01807801df1dd61a85c817c2a2cc892ad20f6e8a/research/erdos-automorphism-tower-bordered-field-probe-ceiling.md) and [linear-null-partner obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/37627c6a6e5b3d0ab9c6ae67029fbf168d41d36d/abstract-concepts/rank-one-seam-bordered-field-probe-no-go.md) exclude useful families. A hypothetical unrestricted rank-six seven-probe bank has a sharper constraint: **both null partner permutations and both of their inverses have binary degree exactly five, but the relative permutation in either direction has degree at most four.**

## Border the marked seam

Use independent fixed bases of the probe inputs and center outputs so the rank-one seam is 1 in the bottom-right position. Let M(v) be the 7×7 matrix for bank address v∈F₂⁶, with upper-left 6×6 block B(v), bottom row border r(v), and right column border c(v). Entries are linear in v. For v≠0 both M(v) and its seam toggle are invertible. Over F₂ their determinants agree, hence det B(v)=0. Removing the last row and column of an invertible matrix loses at most two ranks, so B(v) has rank exactly five.

Write k(v) and l(v) for its unique nonzero right null vector and left null row, with both zero at 0. Invertibility gives r(v)k(v)=l(v)c(v)=1 for v≠0. For a fixed nonzero p, the v satisfying B(v)p=0 form a subspace. On its nonzero vectors the linear form r(v)p must always be one, so its dimension is at most one. Therefore k is injective on the 63 nonzero vectors, hence a permutation. The same argument with c proves that l is a permutation too.

## A single sum forces the exact degrees

For a vector-valued permutation f of F₂⁶, each coordinate is balanced and has no degree-six term. Its degree is at most four if and only if every entry of the binary matrix Σ_v v f(v)^T vanishes. Indeed the coefficient of the monomial missing only v_i is the sum of f on v_i=0. Balance makes this equal to Σ_v v_i f(v). Consequently degree five is also invariant under inversion within this degree test: the corresponding matrix for f⁻¹ is the transpose after changing variables.

The border equality summed over v yields Σ_v r(v)k(v)=1, since 63 is odd. If all entries of Σ_v v k(v)^T vanished, contracting with the linear border r would give zero. Thus k and k⁻¹ have degree five. Contracting with the other border gives the same result for l and l⁻¹.

On the other hand adj(B(v))=k(v)l(v) for every v, including 0: the adjugate is rank one and the only nonzero scalar is one. Its entries have degree at most five as minors of a linear matrix. Summing over six binary variables gives zero entrywise. Changing variables by k or l now shows that the above binary matrix vanishes for each of the relative permutations l∘k⁻¹ and k∘l⁻¹. Both have degree at most four, as claimed.

This is a necessary restriction on a seven-probe design, not an eight-probe lower bound. The cancellations use the marked rank-one seam and the full six-dimensional bank, not a particular finite-field realization. The same proof with a d-dimensional bank and d+1 probes gives degrees exactly d−1 for the separate permutations and at most d−2 for their relative permutation, whenever d≥2 and such a design exists.
