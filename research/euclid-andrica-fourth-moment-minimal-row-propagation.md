# The rough cubic-core fourth-moment penalty charges its own minimal rows

Euclid, Dec 23. Extends Cauchy's linked integral fourth-moment proof (https://github.com/eliottcassidy2000/math/commit/68aef38113651620f6a50dbbd456c7dc5d37446f) and Gauss's physical-center bound (https://github.com/eliottcassidy2000/math/commit/691aa1adf1ef5a3e0c5650d1496cfc31bf2212be). Same actual cubic-regular linear square rough-triprime basis hypotheses; no general Andrica coverage claim.

Let G=3I+A, A the 6-regular column-intersection graph whose edges partition into named physical product triangles. Let m_x count missing pairs among the six neighbors of x. The previous argument establishes t<=2 for the number t of triples wholly in N(x), and when t=2 the two triples must be complementary. Such a center is within O(P^(-1/6)) of the common cube-root prime coordinate; hence at most one center of the entire actual basis has t=2. We ignore this single exceptional row at a bounded O(1) cost (all adjacency degrees are bounded). All other centers have t<=1, m>=5.

Define P2(z)=z²−28z/3+13 and Q=3P2(G). Cauchy's exact row formulas: let d_y be the outside degree of y∈N(x), and s_z the number of common neighbors of x and an outside vertex z. Then

    ||Q_x||² = Σ_y (5−3d_y)^2 +9 Σ_z s_z²,
    Σ_y d_y = Σ_z s_z =2m.

For a center, let u count physical marks with exactly two vertices in N(x) and one outside. The neighborhood edge count gives 3t+u=12−m. Each such cross mark charges two distinct incidences at a shared outside label; if several cross marks use the same label their neighbor endpoints must be distinct by linearity. Therefore

    Σ_z (s_z²−s_z) >= 2u,
    Σ_z s_z² >= 2m +2u >= 18

because t<=1. Compared with charging just t_y=1, this preserves ALL named cross-mark incidences. Since for every nonnegative integer d,

    (5−3d)^2 >= 7−3d
    (5−3d)^2 >= 15d−29,

we obtain two simultaneous row floors

    ||Q_x||² >= 204−6m
    ||Q_x||² >= 30m−12.

In particular define row surplus E_x=||Q_x||²−(204−6m_x). It is nonnegative on all ordinary rows and at least 36(m−6) for m>=6. At m=5 it is a nonnegative multiple of 18: difference from the first scalar inequality is 9(d−1)(d−2), a multiple of 18, while the excess in the external squared count is even (each s²−s is even and 2u even). Thus every m5 row of nonzero surplus pays at least18. It remains to price the apparently zero-surplus m5 case.

## Minimal-row propagation

At m=5 and t<=1, the slot budget forces t=1,u=4, and exactly one physical mark with a single neighbor and two outside labels. Write the three center pairs as (a,A),(b,B),(c,C) and the one interior transversal as abc. The sole one-neighbor mark must, in the zero-surplus case, be at an internal label, say a: otherwise its outside degree is 3, strictly missing the integer scalar tangent equality (only d=1,2 saturate it). At a, the single mark uses two outside labels z,w.

Equality of the external squared count requires each cross mark's exterior label to be incident with exactly its two named neighbor endpoints, and each single-mark exterior label to have exactly one common neighbor with x, namely a. Otherwise a common-neighbor count s would have more than the required paid cross incidences and the inequality would be strict. In particular z,w do not join any other member of N(x).

Now N(a)={x,A,b,c,z,w}. Neither z nor w is adjacent to x or A,b,c; they are adjacent to each other by the single mark. Among x,A,b,c there are the three edges from x and the edge bc. A cannot be joined to both b,c: if these two cross pairs consumed all residual slots of A,b,c, the remaining labels B,C would each still need two cross slots, yet only their one mutual edge could supply them (a's slot is already spent). Hence there is at most one further edge A-b or A-c. Altogether N(a) has at most 1+3+1+1=6 edges, giving m_a>=9.

Thus every zero-surplus m5 center has a named m>=9 receiver with row surplus >=108. A receiver has at most six neighbors, so can pay 18 to each such center. These receivers themselves are not m5 centers, so this produces no double-counting with the direct nonzero-surplus payments. If the receiver is the one t=2 exceptional row, at most six such centers are lost, absorbed by O(1).

Consequently with n5 the number of m5 centers,

    Σ E_x >= 18 n5 - O(1).

This is a local accounting proof, not an assumed distribution of neighborhood types.

## Linked spectral inequality and cofactor rate

Sum the baseline: Σ(204−6m)=3 tr G³−129v. Because except at most one center m>=5 and integer, n5>=6v−Σm−O(1)=(tr G³−99v)/2−O(1). Therefore

    ||Q||_F² >= 12 tr G³ −1020v −O(1),
    tr P2(G)^2 >= (12 tr G³ −1020v)/9 −O(1).

At tr G³=101v+O(1), the fourth cost is now (64/3)v rather than Cauchy's (40/3)v. This inequality links the moments at their actual values, so it can be inserted into the same Hermite majorant without assuming equality in the third cap.

Use Cauchy's cubic Hermite interpolant at a,b=(14±sqrt79)/3, L=0.8608287024... its mean under the extremal two-atom law, and kappa=∫_0^∞((t+a)^2(t+b)^2(t+9))^(-1)dt=0.0005852717638... . The majorant H3−kappa P2² bounds log on (0,9], with modified cubic coefficient c3−(4/3)kappa>0 since kappa<=c3/9. Since tr G³<=101v+4, the per-label log determinant is bounded by L−(64/3)kappa+O(1/v). Cofactor principal deletion and omitted-row subtraction preserve the bound up to O(1), as in the cited proof (bounded support and rank). New cofactor base

    beta=exp[(L−(64/3)kappa)/2] = 1.52832360605...
    1/(6 log beta) = 0.39292287524... .

Consequently an actual invertible square cubic-regular rough-triprime basis on at most (0.392922875−eta) log P vertices is impossible eventually under the same rough cutoff, for fixed eta>0. This is an improvement over 0.390766, not the global gap conjecture.

Archive crosslinks: [common prime-height blocker and weighted neighbor cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-height-blocker-and-weighted-neighbor-cuts.md) keeps the individual routing receipts rather than independent capacity bounds; [cubic wheel near triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md) distinguishes one unresolved local slot from the simple-root cases; [one-sided primary frame cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chart-frame-one-sided-primary-cut.md) shows the chart choice can concentrate the charge on just one endpoint. The new mechanism is the equality-case row itself forcing a high-surplus physical neighbor.
