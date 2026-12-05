# One seven-vertex mark and the golden closest-return bound

## Exact physical census

Use the [physical line and outer-bit convention](README.md). The single common near-outer mark \(D=t_{0,n-2}-t_{1,n-1}\) resolves all ties under (true Hamiltonian count, blue incidences, black incidences) among self-converse classes at orders 6 and 7. There are 2 tied unordered pairs at order 6 (12 self-converse classes), and 11 at order 7 (88 self-converse classes). Three members of the latter count occur inside the triple of canonical masks 1592, 9336, 9522. Each has 151 Hamiltonian paths, 9 blue and 142 black incidences; the respective sums of squared marks are 50, 64 and 78, so the variances are those values divided by 151. The mean is zero by reflection. At order 7, true \(H\) and the variance of \(D_{(02,46)}-D_{(13,35)}\) even distinguish all 88 without either color count. At order 6, \(H\) and the variance of \(D_{(02,35)}\) distinguish the 12.

Replay: fix the ascending spine on 0 through \(n-1\). For each new tile orbit canonicalize by the least full adjacency mask over all vertex permutations (edges in lexicographic order, bit 1 for the increasing arc). Mark as occupied all spine tilings obtained from Hamiltonian permutations; \(H\) is the number of those permutations, not the number of distinct tilings. Canonicalize the full arc complement to test self-converseness. For each tiling with outer bit zero, tally marks at both of its complement-line endpoints, counting a loop twice. A class incidence count is \(H/|\operatorname{Aut}|\); the signature here always uses true \(H\). An independent seven-vertex traversal using this orbit method reproduced all 456 classes, the 88 self-converse classes, the 11 original tied pairs, all 88 distinct augmented signatures, and the three numerators 50,64,78.

## Exact arithmetic of a closest return

Let \(s\) have a symmetric finite integer distribution with 0 and 1 in its support and variance \(V>0\). Let \(L>0\) and all delays \(L+\varepsilon s>0\), with \(\alpha=\varepsilon/L\) irrational. A zero of \(\mathbb E e^{-(L+\varepsilon s)w}-1\) near \(w_n=2\pi i n/L\) has offset \(u\) solving
\[
L u=\log\mathbb E e^{-s(\varepsilon u+i\delta_n)},\qquad
\delta_n=2\pi(n\alpha-\text{nearest integer}).
\]
At \((u,\delta_n)=(0,0)\) the implicit derivative in \(u\) is \(L\ne0\); the symmetric log moment series starts with \(V(\varepsilon u+i\delta_n)^2/2\). Thus the simple zero near a sufficiently good return satisfies
\[
u=-\frac{V\delta_n^2}{2L}-i\frac{\varepsilon V^2\delta_n^3}{2L^2}+O(\delta_n^4).
\]
Conversely any zero \(w=-x+it\) with \(x\to0\) has \(\sum_s p_s(1-\cos((L+\varepsilon s)t))=O(x)\) from the real part of the equation. The 0 and 1 atoms imply that \(Lt,\varepsilon t\) both approach integer multiples of \(2\pi\), so this is the same implicit solution with \(w-w_n=O(\sqrt{x})\) initially. Thus the exact scaled closest-return separation is
\[
\liminf_{\substack{w\ \mathrm{zero}\\|\Im w|\to\infty}}
(\Im w)^2(-\Re w)
=\frac{8\pi^4 V}{L^3}
\left(\liminf_{n\to\infty} n\|n\alpha\|\right)^2.
\]
Any bounded candidate subsequence for the left liminf must approach the axis, so the converse captures all possible improvements; continued fractions give a bounded candidate subsequence.

The [classical Lagrange spectrum](https://www.impan.pl/shop/en/publication/transaction/download/product/83151) has least value \(\sqrt5\) (Hurwitz optimality), attained for \(\phi\) and its continued-fraction equivalents, and second value \(\sqrt8\). Hence the optimal separation \(8\pi^4V/(5L^3)\) is attained by \(\alpha=1/(K+\phi)\) with \(K\) large enough to ensure all delays positive. There is a **strict gap** to the next attainable separation \(8\pi^4V/(8L^3)\), attained by a slope equivalent to \(1+\sqrt2\), similarly shrunk by a continued-fraction prefix. This is not a fixed-width zero-free strip; the separations are on the inverse-square scale.

## Several mirror coordinates

For a symmetric finite distribution of \(D\in\mathbb Z^r\) with positive mass at zero and at each coordinate unit vector, let \(\Sigma\) be its covariance, which is positive definite, and use delays \(L+\varepsilon\cdot D>0\). Put \(\alpha=\varepsilon/L\) and
\[
\mathscr D=\liminf_{n\to\infty}n^{2/r}
  \min_{k\in\mathbb Z^r}(n\alpha-k)^T\Sigma(n\alpha-k).
\]
Then the same reasoning gives the exact scaled separation
\[
\liminf_{\substack{w\ \mathrm{zero}\\|\Im w|\to\infty}}
|\Im w|^{2/r}(-\Re w)
=\frac{(2\pi)^{2+2/r}}{2L^{1+2/r}}\,\mathscr D.
\]
Indeed the zero's real offset is \(-\delta^T\Sigma\delta/(2L)+O(\|\delta\|^4)\) for \(\delta=2\pi(n\alpha-k)\), and the unit atoms force the converse in each coordinate. Positive definiteness ensures the minimizing \(k\) is the unique nearby lattice point on any finite-scaled subsequence. Simultaneous Dirichlet approximation gives a bounded such subsequence, with exact imaginary zeros permitted if the rates are synchronized. This separates the finite metagraph covariance (what the black lines do) from the Diophantine approximation of the chosen delays (how well the clocks synchronize). None of these results identifies analytic zeros with undecorated tournament path counts.
