# Rule 126 has an exact information dimension with a finite error certificate

The [Rule 126 Stern spatial law](https://github.com/eliottcassidy2000/math/blob/c1e3a6a495d2f3f01b93020205f0a9715d39ae64/research/rule126-stern-spatial-collision-dimension-singular-measure.md) has correlation dimension about 0.980399981. Its **local and information dimension is instead approximately 0.988765871**. The dimension has an explicit finite-depth entropy bracket with exponentially decaying error. This is the single-seed Rule 126 live-cell measure, not a result about the Rule 30 center.

Let μ be the folded Stern law and ν its reflection symmetrization, equivalently the law of the iid hyperbinary sum modulo 1. The binary digits of ν are stationary and ergodic under doubling. For a dyadic prefix word w, let U_w be the ordered product of the two Stern matrices
    L = [[1,0],[1,1]],     R = [[1,1],[0,1]],
acting on column pairs in word order (the latest transformation is the left factor). Put A_w,B_w for the two column sums of U_w. Since ν starts at the average of the two extreme root pairs, ν(w)=(A_w+B_w)/(2·3^m) at depth m.

For a Stern pair (a,b) normalized to r=a/(a+b), the next digit has left probability (1+r)/3. Let p_w denote that probability obtained from start pair (1,1) after w, and let H_bin be binary entropy in bits. Define
    H_m = sum_{|w|=m} ν(w) H_bin(p_w),
    E_m = (1/(16 ln 2)) sum_{|w|=m} ν(w)/(A_w B_w)^2.
Then the common information and local dimension h satisfies
    H_m−E_m ≤ h ≤ H_m,
    E_m ≤ (2/3)^m / (16 ln 2).
In particular H_m is a convergent representation with a known truncation error. At m=20, ordinary floating-point evaluation gives H_m≈0.988765871407 and E_m≈1.94×10^(−12); the displayed finite formulas, not rounded decimals, are the bracket.

## Why the extra past can change so little

Conditioning on more past digits changes only the entering normalized Stern coordinate for w, somewhere in [0,1]. The set of possible outgoing normalized coordinates is an interval of width 1/(A_w B_w), by det U_w=1. Thus the predictive probabilities after w lie in an interval of width 1/(3 A_w B_w) contained in [1/3,2/3]. Their conditional mean, given just w, is p_w. On this range the absolute second derivative of H_bin is at most 9/(2 ln 2). A second-order Taylor bound and variance at most one-fourth the squared interval width bound the Jensen gap by 1/(16 ln 2·(A_w B_w)^2). Average over w and send the extra past depth to infinity. Finally each A_w,B_w≥1, so (A_w+B_w)/(2(A_w B_w)^2)≤1, and there are 2^m words, giving the simple exponential estimate.

## Dimension statement

Shannon–McMillan–Breiman for the stationary ergodic ν gives −log₂ ν(I_m(x))/m→h almost surely. Here I_m(x) is the dyadic cell at depth m. This also gives the ordinary ball dimension: conditional digit probabilities lie in [1/3,2/3], so for each ε>0 the chance of a constant run of length ceil(εm) starting at bit m+1 is at most 2(2/3)^ceil(εm). By Borel–Cantelli, eventually the point is not that close to a dyadic endpoint. Balls of radius comparable to 2^(−(1+ε)m) then sit inside I_m(x), while balls of radius 2^(−m) contain it. Let ε tend to zero.

Since ν=(μ+reflected μ)/2, μ≤2ν. The dyadic likelihood ratio μ(I_m(x))/ν(I_m(x)) converges μ-almost surely to a finite positive value, by martingale differentiation of dμ/dν. Its log changes the normalized local exponent by o(1), so the dyadic dimension transfers to μ, and the same endpoint avoidance holds since μ≪ν. The dyadic entropy of μ differs from that of ν by at most one bit (mix μ and its reflection with a fair label), giving the information dimension of μ as well.

The difference from the collision exponent is substantive: rare heavy cells affect q=2 more than typical cylinders. Archive bridges are the [Calkin–Wilf gauge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md), [marked finite versus persistent memory](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [observation at a shared seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). For Stern power recurrences see also [Stanley](https://arxiv.org/abs/1901.04647); the entropy bracket uses a different, determinant-one posterior interval rather than an integer power transfer.
