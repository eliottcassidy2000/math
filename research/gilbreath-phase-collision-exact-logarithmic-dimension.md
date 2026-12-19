# The phase collision set has logarithmic dimension two

For the synthetic cap-two entrance law, fix a positive bias 0 < ρ < 1. Write G_x(a) for the [phase product](https://github.com/eliottcassidy2000/math/blob/31b5a3f165f45967cc8101fc1e3b2c15cf52318b/research/gilbreath-cap-two-geometric-phase-mean-euler-product.md): the j-th occupied bit r, numbered from j=0, contributes 1+ρ^(2^j) a^(2^r). Let E be the parameters in (0,1) where two different phases have the same mean, or equivalently the same product. Write h_s(t)=(log(1/t))^(−s) for small t.

**Theorem.** For s>2 the h_s-Hausdorff measure of E is zero. For 0<s<2 it is infinite already in every right neighborhood of the initial collision a_*+ρ a_*²=1. Thus the logarithmic critical exponent is exactly 2, despite ordinary Hausdorff dimension zero. No claim is made at s=2.

## Upper bound

[Euler's uniform analytic truncation argument](https://github.com/eliottcassidy2000/math/blob/c9fd88f37288f7c679e5671a38265e73f71c91df/research/gilbreath-phase-mean-collision-parameters-dimension-zero.md) covers E on each compact interior parameter interval by O(4^k) intervals of length O(exp(−c 2^k)). Their total h_s-cost is O(2^((2−s)k)). Exhaust (0,1).

## A two-address family of distinct roots

Start with x_*=1 (only bit zero set) and y_*=-2 (all bits beyond zero set). The binary geometric product gives G_x=1+ρa and G_y=1/(1−ρa²). Their difference is ρa(1−a−ρa²)/(1−ρa²), with strictly negative derivative at a_*. Choose a short compact interval I=[a_*,b] with b<1 and derivative bounded above by a negative constant. Freeze the first R bits of both phases to these base addresses. The product and its first derivative converge uniformly on I as R grows, independently of the tails. Thus every extension pair maintains strictly negative derivative on I and strictly negative difference at b, taking R large enough. At a_* the difference is nonnegative by positivity: x can only acquire factors and y cannot exceed its all-ones tail. For the tails below it is strictly positive. Each pair therefore determines one simple root in (a_*,b), with derivative also bounded in absolute value by a uniform upper bound.

Fix an even integer B. In each phase independently, every free block of B bits has exactly B/2 occupied. At the start of every block j_y−j_x=R−2, and throughout every block j_y−j_x≥R−2−B. The latter can be made as large as desired.

Compare two ordered phase pairs whose first discrepancy is at r. In either coordinate changed at bit r, its product increment equals its signed leading term
`±P(a)ρ^(2^j)a^(2^r)`
with relative error O(b^(2^r)), uniformly for a∈I. Here P is the common prefix product in that coordinate and 1≤P≤M uniformly: the sum of higher-factor increments is bounded by a constant times ρ^(2^j)a^(2^(r+1)), whether the bit at r is occupied or not. If both coordinates change at r, the y leading amplitude divided by the x amplitude is at most Mρ^(2^K−1), where K=R−2−B; choose R so this is below 1/4. Thus the two changes cannot cancel. If the other coordinate changes strictly later, its contribution is O(a^(2^(r+1))). To make it uniformly smaller than the first change, insert L common *zero* bits after the R frozen bits in both phases before freeing balanced blocks. The prefix difference at a_* remains positive and all products remain in the same R-neighborhood of the base pair, so every root still exists in I. The rank difference is unchanged; writing D=R+L for the free start now gives j_y≤R+(r−D)/2+B for all r≥D. Thus the late-to-early bound is at most C exp(|log ρ|2^(R+B+(r−D)/2)−|log b|2^r), which is uniformly <1/4 by choosing L large after R and B. This also covers early x. With this padding, at all first discrepant positions r≥D the difference of the two product differences has magnitude ≥exp(−C'2^r) throughout I.

Evaluate this at one of the two roots and use the uniform upper derivative bound for the other product difference. The two roots have separation at least c exp(−C'2^r). The exact lower bound is essential: a truncation estimate alone cannot distinguish the two variable addresses.

## Lower bound from balanced blocks

Give both independent balanced tails their uniform block probability. After n blocks, each ordered cylinder has mass A^(−n), with A=binom(B,B/2)^2. Distinct n-block cylinders in parameter space are at distance at least exp(−C'' 2^(D+Bn)) by the first-discrepancy bound. Accordingly a ball of small diameter t meets at most one level-n cylinder if t lies below this separation. Taking the maximal such n gives a ball-mass bound O((log(1/t))^(−s_B)), where s_B=(log_2 A)/B. (Choose the separations as a strictly decreasing prescribed sequence.) The mass-distribution principle gives positive h_(s_B) measure. For every s<s_B the measure for h_s is infinite. As B increases through even integers s_B tends to 2. The choice of b was arbitrary sufficiently near a_* on the right.

## Transfers and scope

- [Collatz dyadic rung fibers](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md): keep both the depth and the marked exponent. Here they are r and j, controlling different scales.
- [Golay centroid fibers](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265): use equal-count fibers to retain positional variation. Equal Hamming weight B/2 per block does not freeze positions.
- [Bott–Adams marked witness](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md): separate the index of the first visible grade from its retained cost. A rank offset distinguishes simultaneous changes in the two phase tails; padding distinguishes changes at different grades.

This is sharp metric information for the synthetic mean collision locus. It makes no claim about the distribution of actual prime gaps or Gilbreath's conjecture.
