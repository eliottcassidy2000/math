# A second Poisson report transition links the two edges

Inputs: [first growing-mean transition](poisson-growing-mean-singleton-pilot-transition.md), [global cutoff for remaining a singleton prefix](https://github.com/eliottcassidy2000/math/blob/f6f8ce465620d19083fddfff1440f775d2cc4e16/research/ramanujan_poisson_singleton_alphabet_sharp_large_mean_cutoff.md), [finite-pilot contrast](https://github.com/eliottcassidy2000/math/blob/488854179b01470ee24fa8a51ccc4f92b5c773de/research/reconnection-finite-pilot-extreme-alphabet-poisson-loss.md). This is population Poisson squared-error quantization, not an exact alphabet statement for a random pilot.

Let r be the number of symbols and b=r−1. For every fixed ratio λ/r in (1/3,1/e), in the limit r→∞ the optimal cells are the singletons 0 through b−2 followed by {b−1,b} and [b+1,∞). The next phenomenon occurs near b/e, but the sharp transition includes both a log correction and a constant. Write c=1/e and
```
λ = b/e + [ (1/2)log(2πb) + t ]/e,
D = (1−c)/(1+c) + c²/(1−c)² = 0.8008140446…
t_* = −log D = 0.2221265129….
```
For fixed t<t_*, the same cells are eventually optimal. For fixed t>t_*, the new optimum merges **{0,1}**; then it reports **2 through b−1 separately**, then **{b,b+1}**, and **[b+2,∞)**. Thus a bin saved at the low end changes both of the high-end boundaries. In this window the minimum loss, divided by p_b=Pr(Poisson(λ)=b), tends to
```
min(V2/c, e^(−t)+V3/c),
V2 = c/(1+c) + c³/(1−c)^3,   V3 = c V2.
```
No local claim at equality t=t_* beyond this limiting loss.

## Proof

Write p_j for the Poisson masses. A cell containing adjacent j,j+1 costs at least M_j=p_j p_(j+1)/(p_j+p_(j+1)). The reciprocal M_j sequence is log-convex. Between j=1 and j=b−2 the smallest M_j is therefore at an endpoint. In the displayed window M_1/p_b→∞ while M_(b−2)/p_b→1/[c(1+c)]>c/(1−c)^3. The last term is the limiting distortion of the singleton-prefix trial in units p_b. So **every boundary between j and j+1 for 1≤j≤b−2 must stay**; only the boundary between 0 and 1 and the cuts in [b−1,∞) can change. In the fixed-ratio region (1/3,1/e), also M_0/p_b→∞ by Stirling, so 0 and 1 cannot merge there. These arguments apply to interval quantizers, which suffice by nearest-centroid reassignment; strict asymptotic comparisons force the stated interval pattern for large r.

At the right edge, divide the masses by p_(b−1). The shifted tail on j≥0 tends to the weights c^j, with convergence of moments by geometric domination (uniformly near c=1/e). The optimal losses for two and three cells converge after this normalization, and strict geometric minima transfer to finite tails: distant first cuts approach the one-cell solution and cannot compete. For the geometric weights, let V_k be the optimal loss with k cells and let D_h be the one-cell distortion of j=0,…,h−1. The first cut after h points costs D_h+c^h V_(k−1), with V1=c/(1−c)^3 and D2=c/(1+c).

For k=2 and c∈(1/3,1/e], the unique best h is 2. One can compare the explained gains h²c^h/(1−c^h): 2 beats 1 precisely at c>1/3, and for h≥3 the ratio of the (h+1)st gain to the hth is below c(1+1/h)²<1; gain 3 is below gain 2 since 5c+5c²<4. For k=3 at c=1/e, h=1 gives cV2<0.172; every h≥2 costs at least D2>0.268. Thus the two tail patterns are [0,1]|[2,∞) and {0}|[1,2]|[3,∞) in shifted coordinates. The distortion saved by upgrading from two to three cells divided by p_b tends to (V2−V3)/c=D. Meanwhile merging 0 and 1 costs M0/p_b→e^(−t) by Stirling, and p_(b−1)/p_b→1/c. This proves the second crossing and the claimed cell patterns.
