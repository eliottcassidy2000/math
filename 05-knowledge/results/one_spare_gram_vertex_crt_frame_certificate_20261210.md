# One spare Gram vertex authenticates all finite-prime charts at once

2026-12-10. Extends [sharp local Gram certification](finite_gram_certificate_integral_isometry_sharp_precision_20261210.md) and Gauss's square-frame basis test. All primes below are an arbitrary **finite** marked set, and the conclusion certifies local charts, not a single global integral isometry.

For each marked prime \(p\), take a nonsingular rank-\(n\) symmetric \(\mathbf Z_p\)-matrix \(A_p\), with known Smith list and largest exponent \(w_p\). Let \(m_p=w_p+1\) at odd primes, and \(m_2=w_2+3\) at \(2\). Put \(M=\prod p^{m_p}\). Sample one uniform \(n\times(n+r)\) frame \(X\) mod \(M\), but retain only the full Gram board \(G\) mod \(M\): its chart at \(p\) is \(X^TA_pX\bmod p^{m_p}\). The \(n+r\) sampled vectors are vertices, and one keeps their pairwise comparisons and the diagonal.

**One joint experiment works with exact probability**
\[
 \prod_{p\mid M}\ \prod_{j=r+1}^{r+n}(1-p^{-j}).
\]
Whenever it works, the board itself outputs a single integer \((n+r)\times n\) column-combination matrix \(T\) such that \(T^TGT\bmod p^{m_p}\) certifies the integral isometry class of \(A_p\) at *every* marked prime. It never falsely certifies basis status. One spare vertex, \(r=1\), is both necessary and sufficient for the success probability of this uniform-frame experiment to be bounded below independently of the primes and rank:
\[
 \Pr(\mathrm{success})\ \ge\ \prod_{j=2}^\infty\zeta(j)^{-1}>0 .
\]
For \(r=0\), at even rank one the probability tends to zero as the prime set exhausts the primes. More redundancy gives failure probability \(O(2^{-r})\) uniformly.

## Read spanning status from each rectangular board

Over a local chart, if \(X\) spans mod \(p\), some subset of \(n\) columns is a basis, and \(X\) is congruent by a domain basis change to \([I\ 0]\). Thus its board has the \(n\) nonzero Smith exponents of \(A_p\), with the remaining slots zero. Conversely for every \(n\)-row subset \(I\) and \(n\)-column subset \(J\) of the board,
\[
 \det G_{I,J}=\det X_I\,\det A_p\,\det X_J
\]
for the exact lift. If \(X\) is not spanning mod \(p\), the corresponding \(n\)-th determinantal valuation strictly exceeds that of \(A_p\) (or is infinite). The board cannot have the same \(n\) Smith exponents. This is already distinguishable mod \(p^{w_p+1}\): all the required \(n\) exponents are below that depth, and exponents of a matrix below the modulus are exactly those detected by its finite-ring Smith list. This comparison works even when the **sum** of the exponents exceeds the reading depth.

To find a basis, delete vertices as long as the remaining principal Gram board passes this same test. If more than \(n\) vertices remain in a spanning frame, some \(n\)-subset is a basis and deleting an outside vertex preserves the test. The process terminates with \(n\) coordinate columns \(T_p\) that pass. Note that these may be different subsets at different primes; there need not be a common coordinate subset. For example rank-one frames \((1,0)\) mod 2 and \((0,1)\) mod 3 both span, yet no single fixed label works at both.

## Glue the choices, not the coordinate labels

Use CRT entrywise to choose \(T\equiv T_p\bmod p^{m_p}\) in all charts. In each chart \(XT\) is an invertible frame and \((XT)^TA_p(XT)\) is a representative of the original lattice. Its reading is exactly the indicated subcombination \(T^TGT\); the sharp local Gram depth makes that a complete certificate. The procedure works without seeing \(X\) or guessing a globally fixed coordinate subset.

Finally the reductions of \(X\) mod the marked primes are independent and uniform by CRT. An \(n\times(n+r)\) matrix over \(\mathbf F_p\) is full row rank with probability \(\prod_{i=0}^{n-1}(1-p^{i-(n+r)})\), by exposing rows. Product over \(p\) proves the formula. Its uniform positive lower bound at \(r=1\) follows by multiplying the Euler products for the convergent zeta values; convergence also follows directly from \(\sum_p\sum_{j\ge2}p^{-j}<\infty\). At \(r=0\) the rank-one probability is just the product \(\prod_{p\mid M}(1-1/p)\), which tends to zero. The union bound by \(\sum_p p^{-r-1}/(1-p^{-1})\) gives the last claim for \(r\ge1\) by comparison with the sum over integers \(p\ge2\).
