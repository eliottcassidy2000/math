# Rule 180: Poisson law for growing minimal-seam runs

The [fixed-size run theorem](https://github.com/eliottcassidy2000/math/blob/75cfd1b19a1cd493d0ce173ce92b076487b1fedb/research/heraclitus-rule180-minimum-seam-k-clusters.md) extends to a growing number of long chains as long as the successive gaps are all minimal. This also gives an exact two-point limit for the longest such run.

On a uniform Rule 180 ring, retain the anchored starts of Pascal chains of length at least B. Their minimum gap is s=2B+1. Put p=2^(−B−1). Let N_k count starts of k-term runs at successive gaps s (so a longer run contains multiple k-term runs). Suppose B→∞, k→∞, log k=o(B), and n p^k→λ∈(0,∞). Then

* N_k converges to Poisson(2λ/3);
* the longest minimal-seam run is k−1 with probability tending to exp(−2λ/3), and k with probability tending to 1−exp(−2λ/3).

The unit in the exponent is 2^(B+1), not 2^B. The repeated short-gap factor matters exponentially when k grows. The stationary Rule 30 center is not part of this model.

## Proof from the exact gap kernel

Use the [ordered product kernel](https://github.com/eliottcassidy2000/math/blob/43a0b422faf6b75a5cf872c4579a64d8c73d38fc/research/rule180-minimum-seam-collision-poisson.md): K(s)=p, K(d)=0 below s, and K(s+u)=(2/3)p(1+(1/2)(−1/2)^u) otherwise. In particular 0≤K≤p. Thus
`E N_k = n p^(k−1) K(n−(k−1)s) = (2/3)n p^k (1+(1/2)(−1/2)^(n−ks))`
whenever n≥ks.

For the h-th falling factorial moment (h fixed), choose distinct anchors, and choose L=2ks+20 ceil(log₂ n). Under the scale assumptions log L=o(B) and L=o(n). Group nearby anchors by consecutive cyclic gaps at most L; a larger gap exists since hL=o(n). Distinct groups have disjoint run vertices because run span is less than L/2.

If all h anchors are separate, there are n^h(1+O_h(L/n)) tuples. Each contributes p^(h(k−1)) times h long-gap factors (2/3)p(1+o(1)), uniformly: the internal gaps are minimal, and the gaps between runs go to infinity above the seam size. This gives the Poisson factorial moment.

For g<h groups there are at most O_h(n^g L^(h−g)) placements. Every group has at least k distinct starts and some group has at least k+1. Indeed two distinct anchors cannot mark exactly the same k sites: a k-run has one long complementary gap (n−(k−1)s), which picks out its anchor. Joint probability is at most p^(gk+1) by the kernel bound. Thus the grouped contribution is O_h(L^(h−1)p)=o(1). Factorial moments prove the law.

For k+1 the expectation tends to zero. For k−1 the expectation tends to infinity as (2/3)λ/p. The same h=2 split at run size k−1 shows its second factorial moment is asymptotic to the squared mean: separated tuples have the product asymptotic, and nearby distinct tuples contribute at most O(n L p^k)=O(L), negligible compared with p^(−2). So N_(k−1)>0 with probability tending to one. The distribution of N_k now gives both longest-run probabilities.

The [finite-ring boundary decomposition](https://github.com/eliottcassidy2000/math/blob/4e1eb188bd338069465179e823ecb0844f1d2c88/research/weil-rule180-cyclic-run-parity-transient.md), [marked location law](https://github.com/eliottcassidy2000/math/blob/ad3e0f518672246b4bb644bd853aede4bb0ccdad/research/heraclitus-rule180-marked-poisson-locations.md) and [boundary-observer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) distinguish this consecutive short spacing statistic from the count of isolated long starts. No analogous independent model has been shown for actual prime-derived Gilbreath seams.
