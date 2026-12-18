# A rank-two Gram observer needs at most three active registers

The [weighted trace-norm criterion](https://github.com/eliottcassidy2000/math/blob/f5a702c1c97c3439191ec792f07ab9062b89412d/research/littlewood-selberg-arbitrary-observer-weighted-trace-norm.md) gives the sharp finite Gram contrast by maximizing over register weights. For a nonzero skew observer of rank two the optimization is exactly a centered planar enclosing-ellipse problem. At most three active registers always suffice, sharply. This is a finite Gram target result, not a Selberg interpolation theorem.

Write A_ij=det(u_i,u_j) using row vectors u_i∈R² (any real rank-two skew matrix has such a factorization). Let M(d)=Σd_i u_i u_i^T, where d_i≥0 and Σd_i=1. The nonzero singular values of √D A √D are both sqrt(det M): its rank is at most two, and the squared Frobenius norm is 2Σ_(i<j)d_i d_j det(u_i,u_j)²=2det M by Cauchy–Binet. Put t_* = max 2sqrt(det M). This is the observer factor in the earlier contrast formula.

## Ellipse and a sharp pair test

At an optimum M is positive definite. The first-order condition for maximizing log det over its covariance polytope is
`u_i^T M^(-1) u_i ≤ 2 for every i`,
with equality at each active site. Indeed the directional derivative from M toward u_i u_i^T is the displayed quantity minus 2; concavity of log det makes the same condition sufficient. Thus the unit-weight normalized data fit in the centered ellipse u^T M^(-1)u≤2. It is the minimum-area centered enclosing ellipse: if Q≻0 also satisfies u_i^T Q u_i≤2, then tr(QM)≤2 and hence det(QM)≤1 by AM–GM, bounding the area below by the area of this ellipse. Its area is π t_*.

A pair (i,j) of nonparallel registers gives t_*=|A_ij| if and only if every other u_l has coordinates (α,β) in the basis (u_i,u_j) satisfying α²+β²≤1. In fact the best weighting on that pair is one half each; its M maps the condition above precisely to the disk test. This decides exactly when adding registers cannot worsen the single-edge contrast, without any regularity assumption.

## Exact reduction to pairs and triples

The active covariance matrices u_i u_i^T lie in the plane tr(M^(-1)X)=2 inside the three-dimensional space of symmetric matrices. By the elementary planar convex-hull theorem, M is a convex combination of at most three such matrices. Therefore it suffices to scan pairs and triples.

On a triple write α=A_23², β=A_13², γ=A_12². If each is positive and each is strictly less than the sum of the other two, the maximizing weights are proportional to
`α(β+γ−α), β(α+γ−β), γ(α+β−γ)`.
The maximal determinant there is
`αβγ / [2(αβ+αγ+βγ)−α²−β²−γ²]`.
These follow by setting equal the three partial derivatives of αd2d3+βd1d3+γd1d2; the weights are positive, and log det concavity certifies optimality. Otherwise a boundary pair suffices: if all three squares are positive the stationary formulas rule out an interior maximum; if a square vanishes, the two associated u's are collinear and one can choose the larger outer product without decreasing det. In particular the equal-weight directed triangle has factor 2/√3, strictly above every pair's factor 1, showing that three are genuinely needed.

The ellipse here prices the **observer**, not the signal matrix being read. A rank-two certificate, a cyclic three-register gain, and an arithmetic interpolation step are separate questions. Compare [the three-register trace bound](https://github.com/eliottcassidy2000/math/blob/a52258489483637dd67edd1ee45ce29c7b7de699/research/hardy-selberg-multiple-tournament-gram-trace-norm.md), [two-reader phase retrieval on Petersen](https://github.com/eliottcassidy2000/math/blob/d665253fe3968642711a0d603d40139285aa38fe/research/petersen-exact-two-read-nonlinear-port-reconstruction.md), and [integral phase cut pricing](https://github.com/eliottcassidy2000/math/blob/4dcee174c37e6a03bd4b63bb552c30a517a543ff/research/pollock-equivariant-circulation-residue-group-kruskal-davenport.md); each reduces dimension only once the observation preserves the relevant geometry.
