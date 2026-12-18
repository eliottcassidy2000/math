# The discrete microscopic moment frontier for every fixed power

This extends the [discrete second-moment result](https://github.com/eliottcassidy2000/math/blob/ce6e7ce4baa97c2d0d7ce553b73d28fa1ebfa010/research/hardy-littlewood-microscopic-discrete-second-moment-frontier.md) and the [higher-moment leading law](https://github.com/eliottcassidy2000/abstract-structures/blob/76194a05f7fd5800f1ea7c5d5bfadeecb4672204/abstract-concepts/hardy-littlewood-microscopic-higher-moment-spike-law.md). Everything here concerns the cyclic integer-tape comparison, not actual primes.

Keep b=2/3, b<μ<1/√(2 log 3), δ=μ−b, ν=2μ², f_j=(j/ν)e^(−j/ν) and F=bf_1. Score a cyclic tape by the average of f_(M_i(M_(i+1)+M_(i+2))). Fix any real p>1 and impose mean μ and pth moment at most K in the limiting supremum S. Let L(h) interpolate n^p linearly across integers. For large K define h by
```
K = b + δ (L(h)−b)/(h−b),   P = δ/(h−b),   a=floor(h).
```
This is uniquely defined for large K: the ratio is continuous, eventually strictly increasing by the positive secant derivative on every interval, and unbounded. Then
```
0 ≤ FP − (F−S) = O_(μ,p)(exp(−c_(μ,p) K^(1/(p−1)))).
```
Moreover a tape of deficit at most FP+η has exponentially concentrated high support quantitatively: for a threshold A=floor(εa) with fixed sufficiently small ε>0, the fraction of sites at height ≥A but outside {a,a+1} is O_(μ,p)(a²(η+f_A)), up to errors tending to zero as mean calibration becomes exact. This is an absolute frequency bound, not a claim that both plateau heights must appear when h is near an integer.

For the construction, use macroscopic runs of 011, a and a+1 in proportions 1−P, P(1−{h}), P{h}. The mean and pth moment match by definition. Interfaces have vanishing cost and scores are nonnegative. Use a nearby smaller budget before rational approximation if needed.

For the converse, delete the sites of height ≥A. Write q for their frequency, d for the nonnegative gap on the compressed tape normalized by original length, e_1 and e_p for the normalized low moments. As in the second-moment source, D=F−score≥qF+d−3q f_A, e_1≤b(1−q)+CAd and e_p≥b(1−q)−Cd. The last inequality uses only that m^p≥1 at occupied sites, so it applies unchanged for every p>1. The first two bounds use the same clipped occupancy and clipping-loss estimates, independent of p.

Write the chord through (a,a^p),(a+1,(a+1)^p) as τm−c_0, and let G be the normalized sum over high sites of the nonnegative integer chord slack m^p−τm+c_0. Set Q=c_0−b(τ−1); then Q∼(p−1)a^p, τ∼p a^(p−1) and
```
K ≥ b+τδ−Qq−C(1+τA)d+G,
K = b+τδ−QP.
```
Therefore
```
D ≥ FP + d/2 + FG/Q − 3 f_A
```
by choosing ε small enough that FC(1+τA)/Q≤1/2. This proves the exponential comparison, since A≍K^(1/(p−1)). The integer chord slack away from its two endpoints is at least the smaller adjacent second difference at a and a+1 (successive power increments are increasing). These differences are ≍_p a^(p−2), so the bound on G yields the claimed support rigidity.

**The ripple for arbitrary p.** Let h_0 be the smooth height, with h^p in place of L(h), and P_0=δ/(h_0−b). Put ξ={h}(1−{h}). Taylor interpolation gives L(h)−h^p=(p(p−1)/2) ξ h^(p−2)+O_p(h^(p−3)). The derivative of (h^p−b)/(h−b) is (p−1)h^(p−2)(1+O_p(1/h)). Thus h_0−h=(p/2)ξ/h_0+O_p(h_0^−2), first bounding the difference by O(1/h_0) by the mean-value theorem on comparable heights. It follows that
```
P−P_0 = (pδ/2) ξ h_0^(-3) + O_(μ,p)(h_0^(-4)).
```
The relative lattice correction has the same cubic height order for every fixed p, but its budget order is K^(−3/(p−1)). This uses a *marked* adjacent pair of heights and loses information if only the continuous mean is kept. It is not a prime distribution result or a proof of the triangle deficit bound.
