# Exactly when a primitive trace gate attains the recurrence-only path rate

For a degree-r primitive trace gate (r≥2), write α for a primitive element of F_(2^r), γ=1+α, and use the backward phase graph u→u/γ or αu/γ, with cost Tr(u). The [one-phase rate census](https://github.com/eliottcassidy2000/math/blob/8cfa388139c423cb9b7f9a3fd03daa93c14def40/research/erdos-gilbreath-trace-gate-one-phase-path-spectrum.md) showed that the exact minimum mean is at least 1/r and can be larger even at fixed r. Here is a criterion requiring **no cycle-mean search**:

    Minimum mean = 1/r  iff  γ^r = α^k for some 1≤k≤r−1.

Equivalently the minimal polynomial of α must be exactly (X+1)^r+X^k. If the criterion holds, there are exactly binom(r,k) distinct simple minimum-mean directed cycles (not counting cyclic shifts as new cycles). If it fails, the minimum mean is at least 2/(2r−1). A shortest-return refinement below can improve that gap.

## A maximal zero run has only one starting phase

A path with ℓ visited phases has u_j=u_0 γ^(−j) α^(k_j), j=0,…,ℓ−1, where k_0=0 and each increment of k is zero or one. Multiply the visited elements by γ^(ℓ−1)/u_0. They become evaluations at α of

    (1+X)^(ℓ−1−j) X^(k_j).

For ℓ≤r these form a basis of the polynomial space of degree at most ℓ−1: their degrees fit since k_j≤j, and their orders of vanishing at X=1 are distinct. Evaluation at α is injective there. Thus the spans of all length-ℓ path prefixes with the same start are identical, regardless of the chosen moves. For ℓ=r no nonzero phase can give all zeros, by the nondegenerate trace pairing. For ℓ=r−1 the annihilator of the span of 1,α,…,α^(r−2) is a one-dimensional binary space with one nonzero element z. Hence a longest possible zero run starts exactly at

    U = γ^(r−2) z.

Every path starting there spends its first r−1 visits at zero gates, and its next visit is active. In particular there is only **one** starting phase of such a maximal run, despite the different move words.

## Return criterion, exact cycle count, and strict gap

Every directed cycle has gaps of length at most r between its active visits. A cycle attaining the lower bound 1/r must have every gap equal to r. Therefore the phase U recurs every r steps, which requires γ^r=α^k, with k the number of moves of the second type in that r-step block. Conversely if this relation holds, every move word of length r with that many second moves returns from U to U and has exactly one active visit. It is a simple cycle: a repeated interior phase would split the closed walk into two nonempty closed walks, one with zero total cost because the original cost is exactly one. Repeating that zero-cost walk would contradict the r-zero prohibition. Every minimum-mean cycle has the unique distinguished zero-run start U, so exactly binom(r,k) distinct move words count it. The cases k=0 or k=r cannot hold: the polynomial (X+1)^r+X^k then either has zero constant term or has degree below r. For 1≤k≤r−1 it is monic of degree r and hence must be the minimal polynomial if it annihilates α.

If there is no r-step return to U, maximal active gaps cannot be consecutive on a cycle. So the mean gap is at most r−1/2 and the rate is at least 2/(2r−1). More generally let L be the shortest positive return length to U; it is the least d for which γ^d=α^k with 0≤k≤d. If maximal gaps occur, the number of successive active gaps between their starting phases is at least K=ceil((L−1)/(r−1)): that interval is at most r+(K−1)(r−1) steps when it uses K gaps, since the intermediate gaps are not maximal. Thus the rate is at least 1/(r−1+1/K). If maximal gaps never occur the rate is at least 1/(r−1), so the same lower bound applies. This is a lower bound, not a general closed formula for the higher rates.

## Arithmetic replay and connections

The finite test is particularly short: for each 1≤k<r, form the binary coefficient vector of (X+1)^r+X^k and check whether repeated multiplication by X modulo that polynomial visits all 2^r−1 nonzero residues before returning to 1. A full visit makes every nonzero residue a unit, so verifies both irreducibility and primitivity. This reproduces the published degree-2 through degree-8 equality cases. Continuing through 18 gives these additional nonempty k sets:
   
    9: 4,5      10: 3,7       11: 2,9
    15: 1,4,7,8,11,14         17: 3,5,6,11,12,14

There are no equality polynomials at 12,13,14,16,18. For contrast, the degree-ten gate X^10+X³+1 has L=40 by direct finite phase multiplication, K=5 and rate at least 5/46 by this test; its [exact 15/67 value](https://github.com/eliottcassidy2000/math/blob/68271bec08dc7c960c5eaff91d3fc7ed2cbcac94/research/cauchy-gilbreath-primitive-trace-path-cooling-certificate.md) is strictly larger. This distinguishes detecting equality from computing arbitrary means.

The [sharp first-drop recurrence bound](https://github.com/eliottcassidy2000/math/blob/036ebd3d94f30adb700dc0955e78b8647c347a25/research/gilbreath-periodic-gate-linear-complexity-sharp-first-drop.md) marks just one occurrence of the longest zero run. The [marked Collatz first-contact calculation](https://github.com/eliottcassidy2000/math/commit/599da2c2f5e98ab1ccaa88630546b1a3324370a3) distinguishes a first contact from a later meeting; here those are the unique phase U and its first return L, respectively. The [inverse-Pascal tape count](https://github.com/eliottcassidy2000/abstract-structures/blob/5a21e9c07f498ae867d6898a2faeab21c833adac/abstract-concepts/gilbreath-pascal-gate-low-loss-path-polynomial-count.md) also benefits from not enumerating move order during zero runs. None of these results asserts that an actual prime-derived lane is a primitive trace word.
