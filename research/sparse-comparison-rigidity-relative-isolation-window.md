# Isolated vertices govern even rare nonrigidity just above the comparison threshold

Take n labeled vertices, choose exactly M present unordered comparisons uniformly, and orient each fairly. Put N=binom(n,2), p=M/N, and λ=n exp(−np). Fix C>1 and A≥0. Uniformly for
```
log n−A ≤ np ≤ C log n,
```
the nonrigidity probability is
```
(1+o(1)) [1−(1+λ)exp(−λ)].
```
More strongly, conditional on nonrigidity, with probability 1−o(1) the automorphism group just permutes the isolated vertices. In particular when np−log n→+∞ within this window, nonrigidity has probability asymptotic to λ²/2 and almost every nonrigid board has exactly two isolates and symmetry group C₂.

At bounded offset the familiar isolated-vertex law gives an additive approximation. The point here is a *relative* estimate when the event is polynomially rare. It joins the [superlogarithmic visible-degree law](https://github.com/eliottcassidy2000/math/blob/474d206367c79e0896155e51723391d0c9349aef/research/partial-tournament-hole-rigidity-dense-conditioning.md) above the window; at this window its clustered-hole correction has not yet created additional visible neighbors of a typical twin pair.

## Fixed-count conditioning at a small support

Work initially with independent presence p. For events determined by all pairs incident to m≤δn specified vertices, conditioning on the exact M total costs at most an absolute constant (with δ fixed below 1/2), not a power of n. In fact the unaffected F=binom(n−m,2) pairs have an independent Bin(F,p) total. Its maximum probability is O(1/sqrt(Fp(1−p))), by Stirling at the mode, whereas P(Bin(N,p)=M) is bounded below by a constant times 1/sqrt(Np(1−p)). The event's conditional likelihood factor is bounded by their ratio, uniformly in the incident configuration.

An automorphism preserves the isolated set. By composing with the inverse of its permutation on that set, any symmetry other than isolates yields a nontrivial permutation with all moved vertices nonisolated. For a given such support of size m, let D=m n−m(m+1)/2 be the number of incident pairs. At least m/2 of these are present. If an incident unordered pair is fixed, the permutation swaps its endpoints, so it must be absent. Every other incident pair orbit has ℓ≥2 and its orientation-compatible generating factor, marking present pairs by X≥1, is at most
```
(1−p)^ℓ+2(pX/2)^ℓ.
```
The upper bound also covers an endpoint-swapping return by dropping its restrictions. Pulling out (1−p)^D and using log(1+y)≤y bounds the extra factor by exp(O(D(pX)²)) whenever pX=o(1). The present-count requirement contributes X^(−m/2).

Choose δ=1/(8C) and X=sqrt(n)/log n. After summing over at most n^m permutations the upper bound for each support size m≤δn is
```
O(1) λ^m exp(p m(m+1)/2+O(m)) X^(−m/2)
 ≤ O(1) λ^m n^(−3m/16+o(m)).
```
Here the first O(1) is the exact-count conditioning bound. The sum over m≥2 is o(λ²), since λ≤exp(A). This includes the nonisolated swap without assuming disjoint supports.

For larger supports, uniformly over all sets of ≥δn vertices, there are Ω(n log n) incident present comparisons outside an event of probability exp(−Ω(n log n)). This follows by the binomial lower-tail bound and union over at most 2^n sets; conditioning on the total M costs only polynomially here. Use X=n^1/4 and this stronger present-count condition. The excess orbit factor is exp(O(n^1/2 log² n)); the count requirement saves exp(−Ω(n(log n)²)), even after summing over n! permutations. The remainder is o(λ²), since λ is bounded below by a fixed inverse polynomial in this window. Consequently the probability of any non-isolate symmetry is o(λ²).

## Relative isolated-vertex probability

For any fixed r, the probability that r named vertices are all isolated is binom(N−D_r,M)/binom(N,M) with D_r=rn−r(r+1)/2. Expanding its product at M=O(n log n) gives exp(−rnp)(1+o(1)), uniformly. Thus E[(I)_r]=λ^r(1+o(1)) for the number I of isolated vertices and each fixed r. If λ has a positive subsequential limit this proves the Poisson approximation by factorial moments and gives the displayed formula. If λ→0, the second and third factorial moments alone give P(I≥2)∼λ²/2 and P(I≥3)=O(λ³). Combining the two regimes yields the relative result uniformly; the o(λ²) remainder cannot affect it. No independent assumption is made after conditioning.
