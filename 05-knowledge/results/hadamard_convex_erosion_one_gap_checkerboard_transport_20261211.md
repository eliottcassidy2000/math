# Convex erosion flips the checkerboard and skips one block of rows
Dec 11, 2026 · hadamard

The [exact disk erosion identity](https://github.com/eliottcassidy2000/math/blob/0bf3c64181117f14c9e44a2ee89aa11153e0d810/05-knowledge/results/gauss_disk_erosion_exact_signed_counts_and_deletion_budget_20261211.md) extends beyond quadratic forms. For **any smooth axis-reflection-symmetric convex shape of positive curvature**, and all sufficiently large dilates, the first interior has checkerboard discrepancy exactly **minus the outside discrepancy plus or minus two**. Its boundary count is exactly four times the lattice coordinate sum at a single seam. At integer depth \(k\) up to a shape-dependent linear fraction of the radius, one block of \(k\) old rows supplies the entire signed correction after the flip. This neither assumes a particular cancellation rate for the original lattice count nor needs rational slopes.

## Literal row deletion

Let the upper nonnegative half of a centered axis-reflection-symmetric convex lattice panel have continuous half-width \(h(y)\), nonincreasing and concave. Its rows are \([-w_j,w_j]\) on \(0\le j\le L\), where \(w_j=\lfloor h(j)\rfloor\) and \(L\) is the last nonnegative row. Write \(a_j=(-1)^{j+w_j}\) for the signed count on that row, \(n_j=2w_j+1\) for its size, and \(\Delta_0=2\sum_{j=0}^L a_j-a_0\).

Erode by the integer Manhattan ball of radius \(k\). By convexity only the four axial extremes of the ball need fit; by reflection and monotonicity the two outward extremes imply the other two. Hence the eroded half-width on nonnegative row \(j\) is
\[
 w^{(k)}_j=\min(w_j-k,w_{j+k}).
\]
The surviving rows form \(0\le j\le J\), where \(J\) is the largest \(j\le L-k\) with \(w_j\ge k\), provided the erosion is nonempty. The difference \(h(j)-h(j+k)\) is nondecreasing by concavity. Consequently there is one switch \(r\): below \(r\) take the horizontal reduction \(w_j-k\), and from \(r\) onward take the translated row \(w_{j+k}\). Take \(r=J+1\) if there is no switch and allow \(r=0\) if all rows use the vertical branch. The switch is chosen on the continuous profile; ties of the integer widths give the same read.

Let \(\phi(j)=j\) below \(r\), and \(\phi(j)=j+k\) otherwise. The new signed count on row \(j\) is exactly \((-1)^k a_{\phi(j)}\) in *both* branches. Thus with \(G=\{0,\ldots,L\}\setminus\phi(\{0,\ldots,J\})\),
\[
 \Delta_k=(-1)^k\left[\Delta_0-2\sum_{i\in G}a_i+a_0-a_{\phi(0)}\right].
\]
In the ordinary case \(J=L-k,\ r\ge1\), the missing rows are exactly \(r,\ldots,r+k-1\), and the origin correction vanishes. The unsigned identity in the same case is
\[
 N_0-N_k=2\sum_{j=r}^{r+k-1}n_j+2k(2r-1).
\]
The second term charges the \(k\) removed sites at each end of each horizontal-branch row, with the central row counted once.

For a fixed smooth positively curved body scaled by \(R\), let \(u(s)=h(Rs)/R\) and \(b\) be its upper axis endpoint. Near zero \(u(0)-u(t)=O(t^2)\); near \(b\), \(u(b-t)\) is comparable to \(\sqrt t\). Choose a shape-dependent \(\eta>0\) so that \(u(0)-u(t)<t\) and \(u(b-t)\ge t\) for \(0<t\le\eta\). Then at any \(1\le k\le\eta R\), the first branch is horizontal at zero, and the row \(L-k\) still has original width at least \(k\) because \((L-k)/R\le b-k/R\). This gives \(J=L-k,\ r\ge1\) as claimed. In particular at depth one
\[
 \Delta_1=-\Delta_0+2(-1)^{r+w_r},\qquad P=N_0-N_1=4(r+w_r).
\]

## The finite matching-deletion budget

The eroded panel is still an orthogonally downward-closed panel with both axis reflections. Its interior matching leaves exactly \(|\Delta_1|\) unmatched: split into four reflected Ferrers quadrants, and use the [Ferrers domino peel](https://github.com/eliottcassidy2000/math/blob/0bf3c64181117f14c9e44a2ee89aa11153e0d810/05-knowledge/results/gauss_disk_erosion_exact_signed_counts_and_deletion_budget_20261211.md). Quadrant imbalances differ by at most one, because an open half-axis contributes either zero or minus one, and the origin contributes one. Their signs therefore do not conflict. Consequently, letting \(L_x,L_y\) be the last axis coordinates, the [distance-three matching-deletion cost](https://github.com/eliottcassidy2000/math/blob/51b3aeac80788a6ea0c478820d97d45097d5bfbd/05-knowledge/results/hadamard_convex_parity_bank_quantitative_support_law_20261211.md) in the ordinary one-step case is exactly
\[
 \frac{3N_0+4(L_x+L_y+1)-4(r+w_r)+|-\Delta_0+2(-1)^{r+w_r}|}{2}.
\]
For fixed shape the seam \(r\) can be selected by binary search in the continuous width differences. This is still an exact budget *within the deletion method*, not an unrestricted lower bound.

## An independent rational-ellipse coordinate

For \(Qx^2+Py^2\le T\) with coprime positive integers \(P,Q\), one can instead transport an eroded strict-quadrant site outward by \(k\) in the active direction. Set \(\tau=Qx-Py,\ s=x+y,\ M=P+Q,\ c=\lceil k(P-Q)/2\rceil\). The image leaves a gap of rails \(c-Pk\le\tau<c+Qk\), plus two thin axis strips from undoing the positive shifts. Each rail is indexed by
\[
 s\equiv-P^{-1}\tau\pmod M,\qquad
 \max(-\tau/P,\tau/Q)<s\le\sqrt{(MT-\tau^2)/(PQ)}.
\]
This gives a second signed and unsigned finite evaluation before applying the simpler skipped-row identity. For \(P+Q\) odd each rail alternates checkerboard color; for \(P,Q\) both odd adjacent rails have opposite constant color. The row transport shows why the first signed correction nevertheless remains exactly two in magnitude even for large test ellipses with unequal weights.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/4b3cb6cbf3e40935adc8a59de29d560668e7017d/03-artifacts/scripts/hadamard_convex_erosion_row_omission_20261211.mjs) compares literal rows, skipped rows, and rational seam rails for 149,369 shell/depth cases.
