# Near-minimal critical carry words have a rigid endpoint sign profile

This strengthens the [exact leading cubic constant](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md), using its [first-root lower test](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) as a stability certificate rather than merely an extremal threshold. In the unrestricted signed integer model let b=17^r, D=17b+65, a=64/81, tau=log(17)/log(81/64), c=4tau/pi^2. Then:

1. L_min(r) >= c r^3 - O(r^2).
2. For **every** sequence of feasible words with L/r^3 -> c, the normalized digit tape in its first O(r) positions converges locally in L1 to the same alternating sign profile. In coordinate v=(r+1)^2 j/(L-1) the profile is sign(sin(2 sqrt(v))). More precisely, for every fixed V>0,
```
(1/r) sum_{0<=j<= V(L-1)/(r+1)^2}
   |e_j/D - sign(sin(2 sqrt((r+1)^2 j/(L-1))))| -> 0.
```
At v=0 and its isolated zeros choose either sign. This result concerns the digits themselves, not just the existence of one smooth extremizer. It does not impose any pinned-phase identity.

## Exact weighted credit

Write e_j=81y_j-64y_{j+1}, y_0=b, y_L=0, |e_j|<=D, and let E have its first r Hasse coefficients at 1 zero. Telescoping gives sum_{0<=j<L} a^j e_j=81b, hence
```
sum_{0<=j<L} a^j(D-e_j) <= 81*65/17.
```
Every summand is nonnegative. Put k=floor(tau*r), so a^(-k)<=b. In particular sum_{j<=k, j<L}(1-e_j/D)=O(1), with an absolute constant. This is a bounded total defect, not a pointwise o(1) estimate that would require retreating a fixed fraction of the entire ramp.

## The signed endpoint test

Let n=r+1, N=L-1, x_j=j/N, x1=(1-cos(pi/n))/2, and
```
Q(x) = [U_r(1-2x)/n] x1/(x1-x),   s(x)=sign U_r(1-2x).
```
Use the removable extension at x1, and set s(x1)=+1. Q is degree r-1. The linked lower proof establishes uniform boundedness and bounded total variation of Q; alternatively these follow from the sine quotient in the endpoint coordinate n theta, with derivative integrals bounded on the rest of the interval. Since sQ=|Q| on [0,x1] and -|Q| afterwards, its total variation is uniformly bounded too (including one jump), and its integral is zero by Chebyshev sign orthogonality. Therefore |sum_j s(x_j) Q(x_j)|=O(1), uniformly in N by the elementary bounded-variation grid discrepancy.

Write P={j:x_j<=x1}, T its complement within the word. By the Hasse marks sum_j e_j Q(x_j)=0. Subtract the signed extremal ledger to get the exact identity
```
sum_{j in T} |Q(x_j)|(1-s(x_j)e_j/D)
 = sum_{j in P} |Q(x_j)|(1-e_j/D) - sum_j s(x_j)Q(x_j).
```
The left is nonnegative. Since the prefix defects through k are bounded and each extra digit costs at most two, the total weighted discrepancy over ALL j is consequently
```
sum_j |Q(x_j)| |e_j/D-s(x_j)| = O(1+(N*x1-k)_+).       (*)
```
No construction of the word or estimates about its tail were used.

## Second-order lower bound and endpoint rigidity

For shortest words the already established leading constant gives N*x1=k+o(r), with N/n^2 asymptotic to c*r. If N*x1<=k, all integer indices immediately after the first root through k are inside the second Chebyshev lobe for large r. In this o(r)-length range s=-1 and Q uniformly tends to 1/2, the value of the removable endpoint limit (sin(t)/t)/(1-t^2/pi^2) at t=pi. In particular |Q|>=1/4 there. Their contribution to (*) is at least (1/4) [2*(k-floor(N*x1)) - O(1)] by the weighted credit. The right side is O(1); thus N*x1>=k-O(1). Since x1=pi^2/(4n^2)+O(n^-4), the asserted cubic lower bound with O(r^2) error follows. The same argument applies to any sequence at the optimal leading scale.

When N/r^3->c, (*) is o(r). Uniformly on each compact of scaled v=n^2 x, Q(v/n^2) tends to
```
F(v) = [sin(2 sqrt(v))/(2 sqrt(v))] / [1-4v/pi^2].
```
The extension at pi^2/4 is 1/2. This convergence follows by setting theta=2 arcsin(sqrt(v)/n), including the removable root by differentiating numerator and denominator there. F is nonzero except at isolated zeros. Off arbitrarily small neighborhoods of those zeros and of the finitely many sign flips of sin(2 sqrt(v)), both the weight and the eventual agreement of signs are uniform. The number of grid points in the discarded neighborhoods divided by r is bounded by a constant times their total length plus o(1), since N/n^2~cr. Divide (*) by r and then shrink the neighborhoods. This yields the local L1 claim for every fixed V.

For a **pinned** selector the necessary target is now quite specific: at asymptotically minimal length it would have to realize almost all of the designated positive and negative cap in these successive endpoint lobes, not merely supply r vanishing moments. No assertion is made that the phase has such words or that excluding them settles its longer collisions.

## Three fresh archive mechanisms

- [Late-anchor cubic dual stability](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/research/hardy_gilbreath_late_anchor_cubic_stability_20261214.md): its near-optimal banks are forced by summing nonnegative local dual defects, not by assuming the optimal packing. Here the signed Chebyshev ledger does the same across all feasible near-minimal words.
- [Carousel determinant deficit](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/ramanujan_carousel_determinant_deficit_stability_and_cayley_rearrangement_20261212.md): retain the actual weighted sign direction, then remove small zero neighborhoods when translating to edit distance; the carousel theorem itself is not a carry model.
- [Session 52 Fortunate saturation and square-sum path-cover deficit](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session52_saturation_residues_metagraph_20261024/fortunate-square-pattern/THEOREM.md): the nonnegative excess above the right component bound is the useful quantity, rather than the superficial equality bit. Our exact exponentially weighted deficit similarly keeps the missing credit instead of replacing a near-cut prefix by a binary assertion; the old cross-topic finite coincidence itself fails at its next index.

The [Principia frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md) is read-only inspiration; neither the actual pinned same-orbit carry gate nor Gilbreath's prime-2 wall is solved here.
