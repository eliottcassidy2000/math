# The microscopic moment frontier is exact, including its exponentially small score

Fix b=2/3<μ<1/sqrt(2 log 3), δ=μ−b, ν=2μ² and f_j=(j/ν)e^(−j/ν). Let g_m=f_(2m²) be the normalized one-hit score on a constant plateau of height m, and F=b f_1 the unrestricted ceiling. Fix a real p>1. Write L_p(h) for the linear interpolation of m^p between consecutive integers; for sufficiently large K define h by
```
K=b+δ [L_p(h)−b]/(h−b),   a=floor(h),   θ=h−a,   P=δ/(h−b).
```
Then the limiting supremum over cyclic integer tapes calibrated to μ with E M^p≤K is **exactly**
```
S_(K,p) = (1−P)F + P[(1−θ)g_a + θ g_(a+1)].
```
This removes the entire exponentially small ambiguity in [Gauss’s discrete second-moment frontier](https://github.com/eliottcassidy2000/math/blob/ce6e7ce4baa97c2d0d7ce553b73d28fa1ebfa010/research/hardy-littlewood-microscopic-discrete-second-moment-frontier.md) and applies to the [higher-moment spine](https://github.com/eliottcassidy2000/abstract-structures/blob/76194a05f7fd5800f1ea7c5d5bfadeecb4672204/abstract-concepts/hardy-littlewood-microscopic-higher-moment-spike-law.md), with p fixed. The result is about model tapes, not actual prime counts.

## 1. Keep the plateau score when deleting high runs

The lower bound on S comes from three long regions, the periodic 011 background and constant heights a,a+1, with proportions 1−P, P(1−θ), Pθ. Interfaces vanish in the limiting supremum. Approximate by rational proportions with moment slack if needed. The mean and p-moment are exactly the equations above in the limit. The solution h is unique for large K: on each integer interval the derivative of [L_p(h)−b]/(h−b) has the sign of (a−b)((a+1)^p−a^p)−(a^p−b), positive eventually by its asymptotic (p−1)a^p.

For the upper bound take A=floor(εa) with ε fixed sufficiently small, call m≥A high, delete high sites, and denote by d the shortened tape's gap from F multiplied by its fraction of sites. Write q for the fraction of high sites and s for their run count divided by the original length. Let G be the count of good reports (pool cardinality exactly one) in the shortened tape whose old windows touched a high site, and let N be the original length. The [spatial seam lemma](https://github.com/eliottcassidy2000/math/blob/a28ebe3e4c5cf915e84fcdedf9c673d24ef9efd4/research/hardy-littlewood-microscopic-spikes-must-cluster.md) gives s≤C_μ d+2G/N. Good reports not charged to a seam need no special handling.

A window mixing high and low crosses an interface, so there are at most 4Ns such windows. Its score, if nonzero, is at most f_A. A window with all three heights x,y,z high obeys
```
f_(x(y+z)) ≤ (f_(2xy)+f_(2xz))/2 ≤ g_x/2+(g_y+g_z)/4.
```
The first inequality is convexity of t↦(t/ν)e^(−t/ν) at t≥2ν. For the second use f_(2xy)≤(g_x+g_y)/2. For x=y this is equality; for y≥x+1 the ratio to g_x is (y/x)exp(−2x(y−x)/ν)≤(1+1/x)exp(−2x/ν)≤1/2 when x≥A≥2; interchange x,y for the other order. Summing the last display over all-high windows charges each high site at most once, by the coefficients 1/2,1/4,1/4. Untouched low windows survive deletion; the G good affected windows do not count toward their old scores. Hence
```
D ≥ q F + d + f_1 G/N − 4f_A s − (sum_high g_m)/N
  ≥ (sum_high (F−g_m))/N + d/2.
```
The last step holds for large A by the explicit seam bound (and can retain a positive fraction of the G charge). The splitting of mixed and all-high windows is the reason the exponential high-plateau term survives instead of becoming an error bound.

## 2. A score-adjusted integer chord

For c_m=F−g_m choose λ,η so that c_m=λ(m−b)−η(m^p−b) at m=a,a+1. Put u=(a+1)^p−a^p, Δ=c_(a+1)−c_a, and Q=(a−b)u−(a^p−b). Then η=(c_a−(a−b)Δ)/Q>0 and λ=Δ+uη>0 for large a, with η asymptotic to F/[(p−1)a^p] and λ=O_(μ,p)(1/a). The sequence
```
c_m−λ(m−b)+η(m^p−b)
```
is strictly discretely convex for m≥A when a is large: its second difference is at least C_p η m^(p−2)−4g_(m−1), positive uniformly in m≥εa−1 because g decays exponentially in m². It vanishes at the two consecutive integers a,a+1, hence is nonnegative at every integer m≥A. This is the required dual price for the high heights, with no unresolved exponential term.

Let e_1,e_p be the sums of first and pth powers on the compressed low tape, divided by N. The [clipped occupancy and heavy-site estimates](https://github.com/eliottcassidy2000/math/blob/bd9c798c9ee4ce1e3c213cf826bcadd0b89c5f17/research/hardy-littlewood-one-hit-sharp-microscopic-scale-fence.md) give e_1≤b(1−q)+C_μ A d and e_p≥b(1−q)−C_μ d (the latter uses m^p≥1 at occupied sites). Use the chord on the high set to get
```
(sum_high c_m)/N ≥ λ(μ−b)−η(K−b)−C_μ(λ A+η)d.
```
Choose ε sufficiently small so the final error is at most d/4. Then the penalty estimate gives D≥λδ−η(K−b). This is exactly P[(1−θ)c_a+θ c_(a+1)] by the mean/moment equations and the two equality points. The three-region lower construction therefore achieves the upper bound. Errors in calibration vanish with tape length for each fixed K.

The archived uses of [named seams in the Neményi pentagon](https://github.com/eliottcassidy2000/math/blob/bbd1f740f3e7ae1df01318afaa00055343e28a32/research/hardy-nemenyi-marked-pentagon-tournament-compression-forest.md), [one-bit dyadic probing](https://github.com/eliottcassidy2000/math/blob/7be718584bc1b08f37b4d45820f5e5c10a98800d/research/gilbreath-conditioned-prime-mask-xor-fixed-modulus-three.md), and [the 24-piece affine collision audit](https://github.com/eliottcassidy2000/math/blob/27a920028e282319d361c7b7f48e53b1f5f6c54f/research/mondrian-24-affine-shape-collision-spectrum.md) distinguish a compressed read from the data needed at its boundary. Here both boundary and interior have exact costs: mixed windows are paid by seam loss while pure windows obey a two-site convexity inequality. None of these model estimates transfers the score to actual prime blocks.
