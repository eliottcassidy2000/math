# Exact line-to-parabola threshold for faulty polynomial evaluation banks

**PROVED, elementary finite interpolation.** Read [crypto-notes 205, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000205-three-query-lcc-bound/README.md). The source's quadratic Reed–Muller example motivates a target interpolation question. This does not audit or improve its general local-correction lower bound.

Let f range over polynomials of total degree≤d in n≥2 variables over F_q, d≥1. Target is 0 and S is a fixed bank of distinct nonzero sample points. Want exact f(0) when e samples may be wrong and a others erased at named positions. Write F=2e+a. The criterion is that every polynomial g of degree≤d with g(0)≠0 has >F nonzero values on S: if fewer, split their disagreements into the erased set and two error sets, giving one report compatible with two distinct target values. Conversely any ambiguous pair has exactly such a difference. This is ordinary finite-distance reasoning for the target function, not recovery of all coefficients.

## Global minimal budget and equality

Every bank needs at least d+1+F samples. With at most d+F, choose |S|−F points (or none if negative); a product of ≤d affine linear forms avoids 0 but vanishes on those chosen points, leaving at most F potentially nonzero samples. The bound is attained, when q−1≥d+1+F, by distinct nonzero points of one line through 0, since a nonzero univariate degree-d polynomial has at most d roots.

At equality, EVERY valid bank lies on a line through 0. For any d+1 sample subset, if two of its points have different target directions then their affine line avoids 0, hence an affine hyperplane can contain them while avoiding the target. Cover each of the remaining d−1 points by another such hyperplane; the product gives a forbidden polynomial vanishing on all d+1 and leaving exactly F other samples. Thus every d+1-subset has a common target direction, forcing the same direction for all of S. This also proves nonattainment at the minimal count if q−1 is too small.

## Sharp non-line threshold under a target-ray cap

Suppose no ray (line through 0 minus 0) contains more than d samples. Then the necessary sample count rises to **2d+1+F**. To prove it, delete arbitrary F samples if possible, leaving M≤2d points. Partition the retained points by target ray. The complete multipartite graph of possible pairs from different target rays has matching number min(floor(M/2), M−maxpart). (Greedy matching across two largest nonempty parts gives this bound; if a part exceeds the rest, pair each outside point with a point in that part.) Since maxpart≤d and M≤2d, there exist at least M−d disjoint cross-ray pairs whenever M>d. Use one hyperplane avoiding 0 for each chosen pair, and one for each remaining singleton. The number of factors is ≤d. Their product vanishes on all retained samples and not at 0, again violating the distance criterion.

The count is attainable for q−1≥2d+1+F: choose that many distinct nonzero parameters t on the parabola (t,t²,0,...,0). Each target ray contains at most one such point (slope is t). Restricting any degree-d polynomial to the parabola has univariate degree≤2d and value f(0) at t=0. Accordingly at most 2d sample roots are possible if value at 0 is nonzero. This proves exact robust 2d+1+F versus d+1+F budgets under the ray cap. The cap is essential; a bank with a noiseless direct ray but not enough samples on that ray is a separate intermediate question.

For quadratics the noiseless sizes are 3 versus 5, and with one unknown error the sizes are 5 versus 7. The latter requires q≥8 for the displayed parabola bank; this is a finite field size condition rather than a claim about all small fields.

## Exact control and archive

Direct rank tests on all target-excluding three-sample sets in F_q² for q=3,5,7, evaluating [1,x,y,x²,xy,y²], checked 19,376 banks and exactly the collinear ones recover the target. All-degree and mixed-fault statements are analytic.

* [Sparse hyperplane seam Turán threshold](../05-knowledge/results/fermat_sparse_hyperplane_seam_turan_cover_20261211.md): hyperplane incidence becomes a graph support cover. Here a complete multipartite pairing supplies exact polynomial annihilation.
* [Sliced quadratic cooling](heraclitus-gilbreath-sliced-quadratic-cooling-exact-linear-query-fences.md): fewer raw linear reads need a valid structural receipt; our parabola is an explicit degree-doubling receipt, not a claim about actual prime differences.
* [Witt marked height hyperplane budget](littlewood-witt-height-hyperplane-exact-reading-budget.md): named target and excluded direction matter; polynomial vanishing gives the sharp fixed-bank obstruction.
* Peer [projective short-recovery hyperoval gap](erdos-crypto205-hyperoval-short-recovery-blocking-gap.md): direct ray recovery and genuine conic recovery have distinct thresholds, now with a sharp affine fixed-bank mixed-fault extension. This does not settle his higher-dimensional projective erasure threshold.

No general local-correction lower bound, absolute shtuka descent, or Collatz/Gilbreath proof.