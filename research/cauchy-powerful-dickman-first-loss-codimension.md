# The first Dickman cutoff loss is codimension plus one

The [Dickman face tilt](https://github.com/eliottcassidy2000/math/blob/17e04582e4ef3ece573b916a997d1e2e8cc93570/research/erdos-powerful-prime-truncation-dickman-face-tilt.md) retains a fraction of the leading powerful-part density constant. Let F be its d-dimensional optimal face, U uniform on F, and f_i(u)=u_i/m_i the active carrier rates. Define M=max_{i,u} f_i(u)>0. For each i which attains M, let F_i={f_i=M} and c_i=d−dim F_i. Put c=min c_i over those i. Then with cutoff parameter η=M−δ approaching M from below,

    retained fraction = 1 − C δ^(c+1) + O(δ^(c+2)),
    C = (1/[M(c+1)]) Σ_(i:c_i=c) v_i,
    v_i = lim_(s→0+) Pr{f_i(U)≥M−s}/s^c_i > 0.

Thus the first-loss order is determined by the largest exposed subface on which any carrier rate is maximal, not by the total number of sites. Intersections between maximizers do not subtract from the leading coefficient: two simultaneous local penalties only interact at one higher order. The [graph examples](https://github.com/eliottcassidy2000/math/blob/1cba5e9f145992f0784548f199fcae82116171be/research/cauchy-powerful-graph-dickman-cutoff-onset.md) give order one on a pinned face and two on an alternating segment. A k-site simplex, whose maximizers are vertices, gives order k, as in the [single-window knot law](https://github.com/eliottcassidy2000/math/blob/0935ac20c2e3c8d7d7bfbffaef56181ea7211e4e/research/erdos367-935-prime-truncated-dickman-simplex.md).

## Exact geometric coefficient

Triangulate F into full-dimensional simplices respecting its faces. In one simplex with k vertices on F_i, the remaining m=d+1−k vertices have deficits g_j=M−f_i(v_j)>0. If k=0 the simplex contributes nothing for sufficiently small s. Otherwise let t_j be the barycentric coordinates of the off-face vertices. Their joint density for a uniformly sampled simplex point is d!/(k−1)! times (1−Σt_j)^(k−1) on t_j≥0, Σt_j≤1. On the cap Σ g_j t_j≤s, dilation gives the asymptotic probability

    binom(d,m) s^m / ∏g_j + O(s^(m+1)).

The k=d+1 case is the whole simplex, with probability exactly one. The minimal exponent m among these simplices is c_i, achieved on simplices incident to a top-dimensional simplex in the triangulation of F_i. Summing those coefficients with the simplex volume fractions gives v_i exactly. This also proves the required uniform O(s^(c_i+1)) cap error.

## Turning cap volume into tail loss

For small δ all affected Dickman arguments are in [1,2], so with x_i=(f_i(U)−M+δ)_+ the i-th penalty is log(1+x_i/(M−δ))=x_i/M+O(δ x_i). Every penalty is O(δ). Expanding one minus the product, the interaction terms are O(δ times the sum of single penalties), including where maximal subfaces coincide. The tail integral identity gives

    E[x_i] = ∫_0^δ Pr{f_i(U)≥M−s} ds
           = v_i δ^(c_i+1)/(c_i+1) + O(δ^(c_i+2)).

Rates not attaining M never contribute for δ small. This proves the formula, including mixed carrier layers because only their affine rates f_i enter the calculation. It concerns the leading natural-density constant, not the maximum of a finite window.

## Where the lost mass comes from

In the limiting marked model, couple the caps for all active rates using the [independent conditional Dickman marks](https://github.com/eliottcassidy2000/math/blob/bc32f0c4266497372976043007fa1315eb1c8bee/research/erdos-powerful-cover-largest-prime-joint-limit.md). Conditional on failing the weakened cap with η=M−δ and letting δ→0, there is asymptotically a unique failed mark. Among the maximizing rates of smallest codimension its index i has probability proportional to v_i. For that index put S=M−f_i(U). If c>0, the ratio S/δ tends to Beta(c,2), with density c(c+1) x^(c−1)(1−x) on (0,1). For c=0 it is identically zero.

To see the shape, normalize the cap mass by v_i δ^c. Its depth CDF at x in [0,1] tends to x^c. The one-mark penalty is uniformly δ(1−x)/M times 1+O(δ) on this cap, so it multiplies the limiting depth measure by 1−x, whose expectation is 1/(c+1). The pairwise penalty bound above and the conditional independence of the marks give relative probability O(δ) for two or more failed marks. A balanced segment (c=1) therefore loses points with density 2(1−x), not uniformly within the endpoint collar. Limits here take the fixed-cap density asymptotic first, then δ→0.
