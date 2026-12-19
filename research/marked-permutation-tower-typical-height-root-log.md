# A typical nested marked tower has square-root logarithmic height

Choose uniformly from all one-tag initial multisets of ordered arity types with total L leaves. Write H for the parallel carry height, ρ>1 for the solution of ζ(ρ)=2. Then, with natural logarithms,

    H / sqrt(log L)  →  sqrt(2ρ/((ρ+1)log 2))      in probability.

This is the typical scale, not the logarithmic maximum from the [exact height spectrum](https://github.com/eliottcassidy2000/math/blob/75228ab2d0fa048207cc09d9dcc746c738a99ab9/research/marked-permutation-tower-one-tag-padding-gaps.md). It uses full nested arity types rather than one-level partitions.

## Start in the independent geometric model

Give each type of size w an independent geometric multiplicity M, with P(M=j)=(1−e^(−tw))e^(−twj). Conditioning total leaf weight S=L gives the desired uniform law. Put Q=log(1/t). The number of types of size at most x is asymptotic to x^ρ/[−ρζ′(ρ)] by Kalmár's ordered-factorization law, as in the [padding entropy calculation](https://github.com/eliottcassidy2000/math/blob/97093052e370647f8e63819de48ec80c4488d7d2/research/marked-permutation-tower-ternary-start-entropy-gap.md).

A [height-h witness](https://github.com/eliottcassidy2000/math/blob/004d6540cbdcd9ec7f0885aada428ecddcb74590/research/gauss-marked-tower-one-tag-spectrum-and-carry-path-count.md) has initial multiplicity m≥2 at a source of size w and multiplicity exactly one at the h−1 successive parked types of sizes mw,2mw,…,2^(h−2)mw. We work at h of order sqrt(Q).

For the lower bound restrict to m=2 and sources of size in [y,3y/2], where y=1/(t·2^h). These Ω(y^ρ) witnesses involve disjoint multiplicity coordinates: different lengths in the witness have disjoint size bands and at equal length the source is recovered by deleting the fixed prefix. The last parked argument t·2^(h−1)w is between 1/2 and 3/4. Using (1−e^(−v))e^(−v) bounded below by c v on (0,1], and the same bound for the probability of multiplicity two at the source, every witness has probability at least exp(−(log 2)h²/2−O(h)). If h<(1−ε)sqrt(2ρQ/log 2), the total expected count in this bank exceeds exp(c_ε Q), so the probability all fail is at most exp(−exp(c_ε Q)).

For the upper bound put x=t·2^(h−2)mw. Bound each parked probability with argument v by v, except for the last one where we use xe^(−x). Ignore the source probability. This bounds the witness probability by

    2^(−(h−1)(h−2)/2) x^(h−1)e^(−x).

The number of source/arity pairs with x≤X is at most C(X/(t·2^(h−2)))^ρ, by the cumulative arity count and Σ_(m≥2)m^(−ρ)<∞. Summing in intervals [j,j+1) shows the expected number of witnesses is at most exp(ρQ−(log 2)h²/2+O(h log h)); the extra sum of (j+1)^(h−1+ρ)e^(−j) has log O(h log h). Thus it tends to zero for h>(1+ε)sqrt(2ρQ/log 2).

## Conditioning at exactly L leaves

Choose t so ES=L. The positive-real Laplace estimates from the padding argument give ES asymptotic to a positive constant times t^(−ρ−1) and σ²=Var(S) asymptotic to a positive constant times t^(−ρ−2). Thus Q∼log L/(ρ+1). We need P(S=L) asymptotic to 1/(sqrt(2π)σ) and a bound O(1/σ) for the largest atom of S with any h coordinates removed, uniformly over those coordinates.

Here is a Fourier proof of both assertions. For size w in [1/t,2/t], the absolute characteristic function of wM at angle u is at most exp(−c sin²(wu/2)), since e^(−tw) stays in a fixed compact subinterval of (0,1). For |u|≤t, the sum of w² across the types in this band is Ω(t^(−ρ−2)) by the summatory law. Deleting h individual types leaves this bound unchanged in order. Thus the central characteristic-function integral is O(1/σ), dominated after rescaling by a Gaussian. For t≤|u|≤π, use just one available type per integer size in this band, removing at most h terms. When t≤|u|≤C t the sine-square sum is Ω(1/t) by uniform Riemann sums over the compact interval 1≤|u|/t≤C, whose integrals are strictly positive. For |u|≥C t a sufficiently large fixed C gives the same lower bound by summing cos(wu) as a geometric progression. These angles therefore contribute only exp(−c′/t). For the undeleted sum, convergence to the centered Gaussian at u=v/σ follows from the third absolute moment bound O(t^(−ρ−3)) for the sum of the individual centered variables; summing their geometric moments follows by the same Abel estimates, or by splitting sizes at 1/t. Its ratio to σ³ is O(t^(ρ/2)). Fourier inversion and dominated convergence now give the claimed positive central mass and the deleted-sum atom bound.

The very small lower-tail failure probability survives division by P(S=L). For the upper tail, condition separately on each witness's exact h multiplicities: the other coordinates are independent, and their remaining target has probability O(1/σ) uniformly in the witness. Dividing by P(S=L) therefore increases each witness probability by at most a fixed constant. The first-moment upper bound survives conditioning unchanged in order. This proves the fixed-L assertion.
