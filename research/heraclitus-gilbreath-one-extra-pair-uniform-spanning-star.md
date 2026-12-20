# The spanning star is uniquely optimal for every deletion probability once n≥65

[Cauchy's eventual star theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/81034e2578bfc3769bbc5f9878b35483bd8f7ffb/abstract-concepts/gilbreath-one-extra-pair-sharp-linear-constant.md) holds for each fixed 0<p<1. The cutoff can be made uniform: for **every n≥65 and every 0<p<1**, the unique optimal unread graph (up to relabeling that preserves the marked root) is the spanning star centered at the omitted singleton. Hence allowing p to approach zero or one with n cannot create a crossover. The optimal scaled norm is still
```
p² ||inverse||∞ = 3n−8−2p − [(1−p)(n−2)+p²]/(n−2−p).
```
The threshold 65 is sufficient, not asserted sharp. This is the synthetic two-name inclusion panel with one additional pair report, not a statement about prime gaps.

## Uniform shape reduction

Use [Euler's exact row formulas](https://github.com/eliottcassidy2000/math/blob/839f463051ca86d09e7ef48734be387360f81ac6/research/euler-gilbreath-one-extra-pair-panel-linear-noise.md). Put a=n−2−p, u=1−p, q=α_r and D=Σ_i(α_i−q). A candidate need only be considered if every target row costs less than 3n in scaled units, since the spanning star does. The singleton formula gives a Σ_{i≠r}|α_i−q| ≤3n+n−1, so |D|≤5 for n≥15. The empty coefficient is
```
1+uD+[(n−2p)a+un]q−(n−2p)δ_r.
```
Its absolute value is at most 3n, so |q|≤(4n+6)/[(n−2)(n−3)]≤5/n once n≥30. There is no hidden p-dependent constant.

The unread components are a single tree and odd unicycles, by column independence and the n−1 unread edges. If the root were on an odd unicycle (including a tree attached to its cycle), a target cycle edge would force |q|=1/2, impossible. In the root tree, choose an edge incident with the root whose outward subtree has k≥2 vertices, if one exists. Those k coefficients have magnitude |1−q|, all others magnitude at most |q|. Each affected singleton costs at least n−14. For k≥4 this already exceeds 3n; for k=2,3, the crossing pair contributions give the additional lower bound k(n−k)(1−10/n)−1, so the total is at least 4n−53. Thus the root tree is a star.

For an odd component of size k≥4, a target cycle edge gives k coordinates of magnitude 1/2 and all other coordinates magnitude at most 5/n. The singleton cost per marked coordinate is at least n/2−8. If k≥8, these alone exceed 3n for n≥65; for 4≤k≤7 the crossing pairs give an additional k(n−k)(1/2−5/n)−1, so the total is at least 4n−61. Hence every other component must be a bare triangle. This leaves exactly the family of a rooted star plus triangles, without taking a p-dependent limit.

## Compare all surviving shapes uniformly

Write m=n−2. For the spanning-star row formula in Cauchy's note, the empty term stays negative in a neighborhood of q=1/(2a), since its value there is 1−m/2−um/(2a). The part of the slope common to both sides is −2m−2(1+u)a; the two slopes differ by the contribution ∓2ma. The lower slope is negative and the upper is positive for m≥4 and 0<p<1. Convexity thus makes q=1/(2a) the global minimum uniformly. Direct leaf-pair reads cost 4, so the claimed formula is the whole inverse norm.

In a mixed graph let k be the number of root-star leaves, and test a triangle edge. The near-zero formula in Cauchy's note gives left derivative at zero D_k=2(u−k)n+(6+2p)k+2p² and empty kink at q=−f/A_k, with f=(3−p)/2 and A_k=(n−2p)a+u(1−k). Here A_k≥ma, D_k≤2(un+p²), and the right slope at zero is positive (even A_k−a+1−k>0). On [−f/A_k,0] no further sign changes occur: |q|≤f/A_k<1/2, the triangle singleton magnitudes have their indicated signs, and crossing terms retain theirs. If D_k≤0 the minimum is at zero. If D_k>0 the minimum is at the kink: moving across it reduces the derivative by 2A_k> D_k. Thus the saving relative to 3n−8−2p is at most
```
f max(0,D_k)/A_k ≤ (3−p)(un+p²)/(m a).
```
The spanning star's saving is (um+p²)/a. Subtracting this upper bound for the mixed saving gives a difference at least
```
[u(m²−3m−6)+p²(m−3)]/(m a) > 0.
```
We used n=m+2 and 3−p≤3. The separation remains strict even at p approaching one (the second term is then of order 1/n), and no p-dependent starting size is needed.

The exact row formulas were independently checked by directly summing all coefficients on 924 mixed configurations over boundary-near and interior rates and several sizes. The graph reduction and comparison above are analytic; they do not assume those finite checks are exhaustive.
