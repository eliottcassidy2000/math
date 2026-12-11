# One random arc flip gives the root-n Gaussian rate for Hamilton totals

December 11, 2026. Let \(H\) be the number of directed Hamilton paths in a uniformly random labelled \(n\)-vertex tournament, and \(M=n!/2^{n-1}\). [Euler's Hamilton-total Gaussian and atom bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796957740370839) gives the needed Walsh variance ledger. Applying one exchangeable pair to the **full count**, rather than smoothing separately across its higher-degree remainder, gives
\[
 d_{\rm K}\!\left(\sqrt{n/2}(H/M-1),\,N(0,1)\right)=O(n^{-1/2}),\qquad
 \sup_z\Pr(H=z)=O(n^{-1/2}).
\]
These are uniform distribution and anti-concentration bounds, not a local limit theorem or a construction of all Chan–Pak totals.

## Path-forest variance and one-edge influence

Write \(W=\sqrt{n/2}(H/M-1)=\sum_{m\ge1}W_m\), with Walsh degree \(2m\) in \(W_m\). Expanding each ordered Hamilton path in independent arc signs, a supporting forest must consist of paths and isolates. A component with an odd number of edges cancels by reversing just that component. A forest with \(2m\) selected edges and \(k\) nontrivial even paths leaves \(l=n-2m\) components, and its Walsh coefficient before the normalization \(\sqrt{n/2}\) has magnitude \(l!2^k/n!\), by contracting each path and allowing its two orientations. For a fixed ordered list of component sizes, writing the path edge counts as \(2r_i\), there are \(n!/2^k\) ordered forests. Dividing by \(l!\) for the arbitrary component order gives
\[
 \|W_m\|_2^2
 =\frac n2\,\frac{(n-2m)!}{n!}
   \sum_{\substack{r_1+\cdots+r_l=m\\r_i\ge0}}2^{\,|\{i:r_i>0\}|}
 \le \frac n2\,\frac{(4/n)^m}{m!}.
\]
For the inequality, use \(2^k\le2^m\), the composition count \(\binom{n-m-1}{m}\), and \(m\le(n-1)/2\). Coefficients of degrees other than these are zero.

Let \(N=\binom n2\), choose one arc index \(I\) uniformly, and flip its sign to give a second count \(W'\). This pair is exchangeable. Put \(\Delta=W-W'\), \(\lambda=4/N\), and let \(\Delta_m\) be the degree-\(2m\) increment. If \(X\) denotes the independent signs, then
\[
 \mathbb E(\Delta\mid X)=\lambda(W+R),\qquad
 R=\sum_{m\ge2}(m-1)W_m,\qquad \mathbb E|R|=O(n^{-1/2}).
\]
Every monomial flips sign exactly when its support contains \(I\). By relabeling symmetry, each arc has the same sum of squared coefficients containing it at each degree. For **every fixed** index \(i\) this gives
\[
 \|\Delta_{m,i}\|_2^2=\frac{8m}{N}\|W_m\|_2^2,
\]
where \(\Delta_{m,i}\) denotes the increment when that edge is flipped. The [Bonami–Beckner inequality](https://toc.cs.uchicago.edu/articles/v009a029/) gives \(\|\Delta_{m,i}\|_3\le2^m\|\Delta_{m,i}\|_2\); it applies to the whole homogeneous increment, not just to the wedge. Summing with the factorial variance bound,
\[
 \|\Delta\|_3
 \le \sqrt{4n/N}\sum_{m\ge1} (4/\sqrt n)^m\sqrt{m/m!}=O(n^{-1}).
\]
Orthogonality also gives \(\|\Delta-\Delta_1\|_2^2=O(n^{-3})\) and \(\|\Delta_1\|_2=O(n^{-1})\).

## The incidence variance closes exactly at degree two

Use the signed vertex–arc incidence matrix \(D\) of the complete graph, so \(DX\) is the score vector, and set \(L=D^{\mathsf T}D-2I\). The two-edge wedge gives
\[
 W_1=-c X^{\mathsf T}LX,\qquad c=\frac{\sqrt{n/2}}{n(n-1)},\qquad
 L^2=(n-4)L+(2n-4)I .
\]
The last identity uses \(DD^{\mathsf T}=nI-J\). As \(L\) has zero diagonal, the arc-\(i\) wedge increment is \(-4cX_i(LX)_i\). Consequently the conditional variance readout of the wedge is exactly
\[
 V_1=\frac{\mathbb E(\Delta_1^2\mid X)}{2\lambda}
    =2c^2 X^{\mathsf T}L^2X
    =\frac{n-2}{n-1}-2c(n-4)W_1 .
\]
Hence \(\mathbb E|1-V_1|=O(n^{-1/2})\). For the full increment, conditional Jensen and Cauchy–Schwarz give
\[
 \frac{\mathbb E|\mathbb E(\Delta^2-\Delta_1^2\mid X)|}{2\lambda}
 \le\frac{\|\Delta-\Delta_1\|_2\,(2\|\Delta_1\|_2+\|\Delta-\Delta_1\|_2)}{2\lambda}
 =O(n^{-1/2}).
\]
Conditioning further on \(W\) preserves the same \(L^1\) bounds. In particular the wedge variance tends to 1, and the higher degrees have total variance \(O(1/n)\), so \(\mathbb E|W|\le2\) for large \(n\).

Apply [Shao and Zhang, Corollary 2.2](https://projecteuclid.org/journals/annals-of-probability/volume-47/issue-1/BerryEsseen-bounds-of-normal-and-nonnormal-approximation-for-unbounded-exchangeable/10.1214/18-AOP1255.pdf#page=4). With this regression convention its three terms are bounded by the conditional variance error, \(\mathbb E|R|\), and \(2\sqrt{\mathbb E|\Delta|^3/\lambda}\). All are \(O(n^{-1/2})\). Finally any atom of \(W\) is at most twice its Kolmogorov distance to a continuous normal CDF, by taking left and right limits at that atom. No central smoothing or independence of the higher terms from the wedge is assumed.

Fresh archive draws: [voltage incidence-tree stabilizers](https://github.com/eliottcassidy2000/math/commit/a7d793e773724f19484f59301f276e71ddd119b0) suggested checking exactly what the edge permutation group preserves; [Ferrers noise design](https://github.com/eliottcassidy2000/math/commit/4435ff243955f874c18aeb39d3a7b23d1457f11b) suggested applying an arc change before projecting onto low degree; and the [full signed multiplication wedge](https://github.com/eliottcassidy2000/math/commit/7a94feceb61014b6cc595d78d9dcf90815c6307f) suggested retaining all valuation/degree layers instead of trying to read the answer from the leading layer alone.
