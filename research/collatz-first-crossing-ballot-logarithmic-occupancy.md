# A first-crossing ballot bound improves single-orbit occupancy

For either signed shortcut map let S be a set of positive integers closed under the map and on which it is injective. This includes a nonrepeating forward orbit and a primitive cycle. Write F(L) for the supremum of its occupancy over S and all translated intervals of L consecutive integers. Let
```
α = log₃ 2,  θ = H₂(α),  λ = ln(α/(1−α)),
δ* = 3/2 − λ/(θ ln 3) = 0.9862105455…
```
Then uniformly **F(L) ≪ L^θ log log(3L)/(log(2L))^δ***. The exponent θ of L is unchanged from the [fixed-time recursive bound](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md), but the log exponent was 1/2 there. The proof pays for repeated destinations at different stopping times rather than assuming variable-time injection.

## First crossings pay for their multiplicity

Put k=floor(log₂L), and call W_j=o_j−αj the real walk coordinate of the parity prefix, where o_j is its odd count. Its bare affine slope is 3^(W_j). Set a=log₃(k)/θ+d for a sufficiently large fixed d. Split off words whose first crossing W_j<−a occurs by k. At that crossing, −a−α≤W_j<−a because only an even symbol can step down. This interval has length less than one, so at each fixed j there is at most one possible o_j. Thus each such cohort has one common slope, at most 3^(−a). Its signed carry is bounded in absolute value by (3/2)^k, since each step amplifies by at most 3/2 and introduces at most 1/2. It lands in one translated interval of length at most U=ceil(L·3^(−a)+2(3/2)^k+3). Injection holds within each fixed-time cohort. Across cohorts we simply sum the k separate bounds, charging kF(U) even when some destinations coincide.

Let φ(L)= L^θ log log(3L)/(log(2L))^δ*. Since U∼3^(−d)L k^(−1/θ), the ratio kφ(U)/φ(L) tends to 3^(−dθ). Pick d making this less than 1/2. Induction with one uniform constant over all translations and choices of S absorbs these cohorts.

## The survivors pay a ballot factor

Tilt the k bits to independent Bernoulli(α). Their centered walk W has bounded increments and mean zero. A word of endpoint W_k=s has probability 2^(−θk) exp(λs). For a nonnegative integer b, surviving above −a and ending with a+W_k in [b,b+1) under this tilt has probability at most C(a+1)(b+2)k^(−3/2). To see this, split into three independent blocks of comparable lengths. The first must survive above −a. Reverse and negate the last block's increments; on the specified endpoint event it must survive above −b−1. Each survival bound is O((1+barrier)/sqrt(k)) by Lemma 3(iii) of [Addario-Berry and Reed](https://arxiv.org/pdf/0802.2491) applied to the respective centered law. Conditional on these two outer blocks the middle sum must lie in a unit interval, at cost O(1/sqrt(k)) by the binomial maximum bound. Dropping the middle survival constraint is harmless for an upper bound.

Undoing the tilt multiplies by at most 2^(θk) exp(λa−λb). Sum over b, using convergence of Σ(b+2)exp(−λb). The surviving word count is O(2^(θk) exp(λa)(a+1)k^(−3/2))=O(φ(L)). Each parity word of length k has one residue class modulo 2^k by triangular inversion and thus at most two representatives in the input interval. These survivors plus kF(U) close the claimed induction.

## Consequences and scope

For a fixed nonrepeating orbit the [signed table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) compares height to the bare multiplier A_j. At the critical power 1/θ, A_j exceeds j^(1/θ)(log j)^η at density-one times for every η<δ*/θ≈1.03816: the exception bound through N is O(N(log N)^(θη−δ*)log log N). Also Σ A_j^(−θ)(log(2+A_j))^(−q) converges for q>1−δ*≈0.01379 by dyadic height summation.

This uses the [one-outgoing-arc dynamics and the distinction between static carry cells and visited addresses](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md). It limits occupancy of a hypothetical escaping orbit but does not exclude one.
