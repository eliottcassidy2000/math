# Higher-rank Smith pivot clocks and the one-digit rank-metric bank

Combine the [higher-digit rank-one clock](https://github.com/eliottcassidy2000/math/blob/f42517e14e2eb2fadfde298bc4d5c2ebe6d0f33d/research/project11_higher_smith_pivot_digits_exact_switching_clock.md) with the [residue Grassmannian clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1cb698ff1cd2b6fe00c450171d9c5ec9a71e1a11/notes/project11-grassmannian-rotating-pivots-exact-and-one-digit-banks.md). Arbitrary rank-\(r\) optimum directions at depth \(h\) can be scheduled at the same sharp projective-prefix speed. But one unit of allowed loss is no longer described by just forgetting the last digit: over the final lift fiber it is a rank-one ball.

## Exact saving and clock

Let \(G:R^d\twoheadrightarrow R^r\) be a split quotient and identify its direction modulo \(\pi^h\) by its primitive row module. Prescribe the marked integral kernel
\[
 K(g,G)=\pi^g(\ker G+\pi^hR^d).
\]
If \(F:R^d\twoheadrightarrow R^r\) is the chosen read, let \(\beta_1,\ldots,\beta_r\) be the invariant valuations of \(F|_{\ker G}\), padded by infinities. Since \(F\) is surjective, its image on \(K\) has quotient length
\[
 gr+\sum_{j=1}^r\min(h,\beta_j).
\]
Consequently the excess cost above the optimum is \(\sum_j(h-\min(h,\beta_j))\), zero exactly when \(F,G\) have the same row module modulo \(\pi^h\).

If two target modules agree through depth \(c\), then
\(\pi^t(\ker G'+\pi^hR^d)\subseteq\ker G+\pi^hR^d\)
holds exactly for \(t\ge h-c\). Indeed it asks that \(G\) annihilate \(\ker G'\) modulo \(\pi^{h-t}\). This is inclusion into the split row module of \(G'\) there, and inclusion between primitive rank-\(r\) summands is equality because the coefficient matrix is invertible in residue. Thus the containment test is symmetric. The two kernel containments as precision changes give the lower bound \(2(h-c)\) on a switch. The [three-row rank-one construction](https://github.com/eliottcassidy2000/math/blob/f42517e14e2eb2fadfde298bc4d5c2ebe6d0f33d/research/project11_higher_smith_pivot_digits_exact_switching_clock.md) generalizes verbatim by replacing its marked functional by the \(r\) rows of \(G\), and its two background coordinate rows by all \(d\) coordinate rows. The same residue-prefix ultrametric controls every earlier and later row. Thus the construction meets the bound for an arbitrary itinerary. If \(N_k={d\brack r}_q q^{(k-1)r(d-r)}\), the earliest all-direction tour ends at \(h+2\sum_{k=1}^h(N_k-1)\), by ordering final directions consecutively within every lower-prefix node. These formulas price the clock under this specified lattice shape, not the smallest possible target dimension.

## Allowing one unit of loss, \(h\ge2\)

If the total loss is at most one, every \(\beta_j\) is at least \(h-1\), so \(F\) must match the prescribed prefix through depth \(h-1\). Inside one such fiber, use a split chart and normalize the \(r\) pivot columns to the identity. Lifts are then graphs of matrices \(A_0+\pi^{h-1}U\) modulo \(\pi^h\), where \(U\in\operatorname{Mat}_{r,d-r}(\mathbb F_q)\). Evaluating the read on the marked kernel gives \(\pi^{h-1}(U_F-U_G)\) after the same normalization. Therefore the loss is **exactly the rank of \(U_F-U_G\)**. The optimal one-loss bank for the complete depth-\(h\) tour has size
\[
 N_{h-1}\;K_q(r,d-r;1),
\]
where \(K_q(r,d-r;1)\) is the minimum number of radius-one balls in the rank metric covering all \(r\times(d-r)\) matrices. Necessity separates distinct prefixes; sufficiency uses an independent cover in every prefix fiber. This avoids equating a residue intersection with a higher-digit lift.

For binary two-plane pivots in dimension four, \(K_2(2,2;1)=3\). To see the lower bound, translate one center to zero, and by invertible row and column operations reduce the second center to \(E_{11}\) or \(I\). In either case two matrices have both determinants nonzero: for \(E_{11}\) they have lower right entry 0 and off-diagonals 1; for \(I\) they have trace 1 and off-diagonals 1. Three centers \(0,E_{11},E_{12}\) cover: for any matrix, among the resulting three possible first rows at least one is 0 or equal to the fixed second row (if that row is zero every choice works). Thus at depth two the full exact bank has 560 reads, but a loss-one bank needs exactly **105**. It is three per old two-plane, not one per old plane or three for the entire clock.

The [marked lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) motivates preserving the prefix before comparing the residual move. The [nested named-link frontier](https://github.com/eliottcassidy2000/math/commit/6edbffe4c8f3d7c86913003530133918333c0935) separates the named ports from the redundancy budget. The [fixed-intercept Witt locator](https://github.com/eliottcassidy2000/math/blob/a16a9ab06dcfeb8be918b4dff7241fed7081794b/research/project11_fixed_intercept_named_residual_failure_locator.md) is a separate application of fixing a prefix or common frame before counting the remaining directions. This is a finite shortened-module comparison, not a claim about the original proof's global pivot.
