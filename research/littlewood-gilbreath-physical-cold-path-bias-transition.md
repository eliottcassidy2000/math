# A physical Gilbreath scanner where the optimal order switches with bias

The [cold-component completion theorem](https://github.com/eliottcassidy2000/math/blob/b6348cefbc8375021195d55230a4c7850f8b5b40/research/littlewood-gilbreath-overlapping-dyadic-cold-certificates.md) gives the worst-case number of reads. For expected reads, [the complete-graph schedules](https://github.com/eliottcassidy2000/math/blob/b6594e40c221c7f91d83275770ac059c85f3c1ce/research/gauss-gilbreath-biased-cold-forest-optimal-order.md) can already defeat one-step greedy. Here the comparisons lie on a **physical depth-one path** and the expected-order transition can be computed exactly.

Take 12 consecutive initially even slots. The depth-one outputs test neighbors. We have already read cold on all the internal edges of four consecutive blocks of sizes (4,1,3,4). The only remaining tests are the three interblock edges, denoted L,C,R from left to right. A hot report stops the scan. There is no benefit to an adaptive choice off the all-cold branch, since any other branch has already stopped.

Write a=max(theta,1−theta), r=(1−a)/a and U_s=1+r^s. The probability mass of each all-cold prefix is proportional to the product of U_s over its components: the factor a^12 is shared. The expected number of further reads is the sum of the masses at times 0,1,2 divided by the time-zero mass. Greedy chooses C first (merge sizes 1 and 3, which minimizes next-step survival by the component bias formula). Its component sizes after the first and second reads are (4,4,4), then (8,4). The competing order L,R,C gives (5,3,4), then (5,7).

These are the only orders that can be optimal for 0<r<1. If R is first, following with C gives the same second-stage sizes as greedy and is worse at the first stage; following with L gives the same second-stage sizes as L,R,C but is worse at the first stage. If L is first, then R is better than C at the second stage because (1+r^5)(1+r^7)<(1+r^4)(1+r^8). Thus the exact difference (greedy minus L,R,C) in unnormalized expected cost is
```
U_4^3 + U_8 U_4 − U_5 U_3 U_4 − U_5 U_7
 = r^3 (1−r)^2 (−1+r+r²+r³−r⁴).
```
The last factor is strictly increasing on (0,1), with root r_0=0.58069183199… . So for 1/2<a<0.63263438183… the ends-first order wins; for larger bias, center-first wins; at the threshold they tie. At exactly fair bias all orders tie. At theta=3/5 the expected values are respectively 3216825/1646575 and 3220497/1646575. This is a physical line-window counterexample, not the unrestricted graph of test pairs.

For contrast, if a single fixed probe component is connected to every other component and those are the only available edges (a star), sorting leaf components by increasing size is optimal at every common bias. Swap adjacent inverted leaves: after both reads the conditioning is the same, and the first survival probability alone changes. It increases with leaf size because the root component's probability of the majority label is at least 1/2 and the leaf's majority probability increases with size. That proves the exchange inequality after every prefix. Such stars can arise from different dyadic depths measured against one common endpoint.

This is a finite synthetic scanning problem with independent input hot bits before conditioning. It does not assume the corresponding read menus or bias on actual prime gaps.
