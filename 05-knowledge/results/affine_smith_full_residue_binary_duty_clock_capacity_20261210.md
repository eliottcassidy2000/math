# A pinned Smith clock has a binary duty profile and an exact rate capacity

December 10, 2026. Continues the [full-residue deletion law](affine_smith_full_residue_inhomogeneous_poisson_20261210.md) and Euler's construction programming arbitrary measures with an overprovisioned clock. At the efficient clock scale, its exact possible intensities are the measures whose densities fit within the clock rate. In addition, for any prescribed residue, *all fixed-rank-offset measurements see the same normalized duty profile*.

## Binary approximation uniform in the pinned residue

Put \(n=d-1\), \(M=p^t-1\), and read the nonzero residue by a periodic base-\(p\) word which is neither all zero nor all maximal. Set \(L=\lfloor\log_p n\rfloor\), and let \(b_j=1\) when the rotation starting at \(j\) begins with at least \(L\) maximal digits, and \(0\) otherwise. For fixed \(k\ge 1\), set \(w_{n,k}=k^n/n!\). If \(\zeta_j\) is the normalized rotated residue, then
\[
 \frac1t\sum_{j=0}^{t-1}
 \left|\frac{V_n(k-1+\zeta_j)}{w_{n,k}}-b_j\right|
 =O_{p,k}(1/\log n).
\]
The same estimate holds simultaneously for finitely many fixed \(k\). It is independent of \(t\) and of the word.

To see this, let \(\ell_j\) be the number of consecutive maximal digits starting at \(j\). The first subsequent digit is nonmaximal, so the base-\(p\) expansion gives
\[
 p^{-\ell_j-1}\le 1-\zeta_j\le p^{-\ell_j}.
\]
Writing \(\delta_j=1-\zeta_j\), the volume divided by \(w_{n,k}\) differs uniformly from \((1-\delta_j/k)^n\) by at most \(n(1-1/k)^n\) for \(k>1\), using the unrestricted simplex and subtracting the union of its \(n\) forbidden caps. For \(k=1\) it is exactly that power. If \(\ell_j<L\), the power is bounded by \(\exp(-p^{L-\ell_j-1}/k)\). If \(\ell_j\ge L\), its difference from 1 is at most \(p^{L+1-\ell_j}/k\). A maximal run of digits contains only one site at each remaining length \(\ell\); these two error bounds sum to a fixed constant on a run. There are at most \(2t/L\) runs of length at least \(L/2\). The shorter runs, and positions with nonmaximal leading digit, all have errors at most \(\exp(-\Omega_{p,k}(\sqrt n))\). Combining the two bounds proves the estimate. In particular, periodic words cannot maintain a positive fraction of genuinely intermediate limiting weights at this scale: the transition region occupies only a vanishing fraction of sites.

## Exact efficient-clock capacity

Suppose \(t w_{n,k}\to\tau\in(0,\infty)\). A finite measure \(\mu\) on the unit clock circle can occur as a limiting intensity for the full-residue conditional Poisson repair process **if and only if**
\[
 0\le \mu\le \tau\,dx.
\]
Necessity follows even without the duty approximation: every single weight is at most \(w_{n,k}\). Testing against any nonnegative continuous function and taking its Riemann sums gives the stated domination.

For sufficiency put \(g=d\mu/(\tau\,dx)\in[0,1]\). Divide the clock into \(n\) successive bins of nearly equal length. In each bin, fill an initial segment with maximal digits for a proportion equal to the average of \(g\) over that bin (round to the nearest digit), then write zeros. If the entire word is all maximal or all zero, flip one digit to make the represented residue nonzero and canonical; this modifies at most \(O(L)\) duty sites. The duty indicator differs from the binary fill at only \(O(nL)\) positions (including rounding), negligible since efficient \(t\) is factorial-scale. The empirical duty measures converge weakly to \(g\,dx\) by uniform continuity of the test functions on bins. The uniform approximation gives intensity \(\mu\), and the full-residue Poisson theorem gives the desired point process. If \(\mu=0\), the expected number tends to zero and no positive-intensity theorem is needed.

Consequences: total mass \(a\) requires at least \(t\sim a/w_{n,k}\) to first order, and that minimum is attainable for uniform intensity. A bounded prescribed density \(f\) requires \(\liminf t w_{n,k}\ge\|f\|_\infty\) and equality is attainable when \(\|f\|_\infty>0\). An atom, an unbounded density, or a singular Cantor intensity requires \(t w_{n,k}\to\infty\), consistent with the longer-clock programming construction. The same duty approximation also says that on a single sequence of words the *normalized* profiles \( (t w_{n,k})^{-1}\sum_j V_n(k-1+\zeta_j)\delta_{j/t}\) have the same weak subsequential limits for every fixed \(k\), even when their unnormalized total masses have different scales. This last assertion is not a simultaneous Poisson claim at several ranks.
