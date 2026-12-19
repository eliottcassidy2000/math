# Exact entropy activation at a marked support face

[The fixed-board continuity theorem](./absolute-shtuka-source-height-continuity-at-differentiable-shifts.md) gives a uniform δ log(1/δ) bound even across faces. Along a specified feasible mass direction, the coefficient of that logarithm is an **exact finite linear program on the original support**. It counts the maximum mass forced onto positions that had zero mass on the original face. If the direction stays in the face, the logarithmic term vanishes. This is a statement about the actual supported entropy objective on a fixed board, not about differentiability of the source shift functional.

## The activation problem

Let E be the allowed positions of a matrix with positive magnitudes a_ij on E. For row sums one and feasible column masses s, write H(s) for the maximum of Σw log a−Σw log w. Let s₀ be in the relative interior of its minimal feasible face, W₀ its optimizer, and Z the allowed positions with W₀,ij=0. Fix a direction δ with s(t)=s₀+tδ feasible for all sufficiently small t>0. Then
```
H(s(t)) = H(s₀) + t log(1/t) · A(δ) + O(t),
A(δ) = max_D Σ_(ij∈Z) D_ij,
        Σ_j D_ij=0,  Σ_i D_ij=δ_j,  D_ij≥0 on Z.
```
All D are supported on E; their other entries may be signed. The optimizing D explicitly supplies a first-order achievable transport. In particular the coefficient is not the total variation in the column masses.

## Proof

Expose the minimal mass face with a column potential h, and put b_i=max(h_j over allowed entries of row i). Its tight positions are b_i=h_j; equality of the exposed objective is equivalent to occupying only them. At s₀ every tight position can have positive mass in some feasible plan: first give that position positive mass in a plan on the face, then use relative interior to mix the image of that plan with another mass vector on the face to reach s₀. The row entropy at zero consequently forces W₀ positive at every tight position, by the same small-mixture argument as in the [optimized matching proof](./absolute-shtuka-source-height-optimal-transport-conditioned-matching.md). Hence Z consists exactly of positive-gap positions b_i−h_j>0.

For any feasible plan at s(t),
```
Σ_(ij∈Z)(b_i−h_j) w_ij = −t h·δ.
```
Therefore every new entry is O(t) uniformly over the whole feasible fiber. The activation LP is nonempty (take (W−W₀)/t from any such fiber) and its objective is bounded by the same exposed-gap equation; hence a maximizer exists. If Z is empty the coefficient is simply zero.

For a maximizing D, W₀+tD is feasible when t is small and the positive old entries have an ordinary O(t) expansion. On Z, write w=tD. Their entropy contribution is t log(1/t) Σ_Z D+O(t), proving the lower bound. Conversely, at the positive entries of W₀ the gradient of the concave objective is a sum of row and column potentials on that restricted support, by the ordinary constrained first-order equations. Its inner product with the change of positive entries is O(t): the row and column residuals are the prescribed changes minus the O(t) mass sent into Z. Concavity bounds the old-entry score above by this tangent term. Finally on Z write w/t=u, uniformly bounded by the exposed-gap equation; its cost is t log(1/t) Σ_Z u+O(t). The difference (W−W₀)/t is feasible for the activation LP, proving the upper bound whether or not its old-entry coordinates stay bounded.

## Interior response: the column Laplacian

On the relative interior of any fixed face, discard the inactive positions. The positive optimizer has row softmax form
```
w_ij = a_ij exp(λ_j) / Σ_(h allowed in row i) a_ih exp(λ_h).
```
Thus s is the gradient of the sum of row log-partition functions. Its Jacobian is the column Laplacian L with off-diagonal entries −Σ_i w_ij w_ik. Its kernel consists of constants on each connected component of the active column co-support graph, since its quadratic form is a sum of row variances. On the tangent space of feasible column masses it is invertible. The implicit function theorem gives an analytic optimizer and Hessian `∇²H=−L^+` on that tangent space. The entropy budget therefore loses a genuine quadratic amount around an interior tangent plane, and is locally Lipschitz there, so a square-root mass estimate at a smooth marked shift no longer picks up the extra boundary logarithm.

This exact face coefficient prices how much of an old support can be kept. The [prime-bank upgrade problem](./gilbreath-wrong-sign-upgrade-penalty-actual-primes.md) likewise charges new physical coordinates but uses a discrete mask problem. The [fractional layer gluing obstruction](./absolute-shtuka-fractional-layer-prime-simplex-obstruction.md) is different: it can fail even before transport optimization because no common law gives the requested prime reports. The [marked pair-grid reconstruction](./absolute-shtuka-pair-filtration-shared-grid-exact-difference-reconstruction.md) recovers pair data, but does not impose the column graph or supply its face.
