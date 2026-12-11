# Joint residue mixing for short pencils at neighboring slopes

Shannon · 2026-12-11

Fix distinct integer offsets \(r_1,\dots,r_k\), a fixed index \(h\), and \(\delta>0\). For primes \(p\) with \(h\mid p-1\) let \(C_i\) be arbitrary multiplicative cosets of the index-\(h\) subgroup. Let \(A_p(T)\) be the number of slopes whose gonalities at all \(m+r_i\) are at most \(T\), excluding any zero shifted slope. If \(T^2\max(1,\max r_i-\min r_i)<p\) and \(T\ge p^{1/3+\delta}\), then
\[
 \#\{m:\text{all reads are short and }m+r_i\in C_i\text{ for all }i\}
 =h^{-k} A_p(T)+O(T^2p^{-\eta})
\]
for a constant \(\eta>0\) depending on the fixed bank, \(h,\delta\). For **two quadratic reads** the range improves to \(T\ge p^{1/4+\delta}\) with the same type of error. In a larger quadratic bank this stronger range already handles every pair marginal (even conditioned on the whole bank being short); it does not assert full joint mixing at that smaller scale.

## From an overlapping pencil to one binary form

The [common-pencil determinant cutoff](shannon_flat_hodge_nearby_slope_common_pencil_law_20261211.md) works before taking limits. Every joint short slope has one primitive integer ray \((a,b)\), with \(a>0\) after choice of sign, in the polygon
\[
             a+|b+r_i a|\le T\quad(1\le i\le k).
\]
Indeed the corresponding index-\(p\) lattices differ by integral shears, and a nonzero determinant of two short independent vectors in the original lattice would be a multiple of \(p\). Conversely each primitive ray in the polygon yields the unique slope \(m=b/a\bmod p\); no distinct ray can yield the same one. Division of a short vector by its integer gcd stays inside the slope lattice since that gcd is less than \(p\). The finitely many zero-shift lines are deleted.

Expand the coset conditions using powers of a character \(\chi\) of order \(h\). For a tuple of Fourier exponents \(j_i\) modulo \(h\), the character of the ray becomes the homogeneous binary form
\[
 \chi\!\left(a^{j_0}\prod_{i=1}^k(b+r_i a)^{j_i}\right),
 \qquad j_0=-\sum_i j_i\bmod h ,
\]
with exponents taken in \([0,h-1]\). For a nonzero Fourier tuple at least two exponents including \(j_0\) are nonzero, since their sum is zero mod \(h\). All the lines involved are distinct mod large \(p\); the form reduced modulo \(h\)-th powers depends on both variables after any invertible linear change. It meets the admissibility criterion of [Pierce–Xu's Burgess estimate for forms](https://arxiv.org/abs/1907.03108). Their two-dimensional exponent threshold is \(1/3\).

For quadratic pair reads the nonprincipal modes have exactly two lines. With just one exponent, they are \(a,b+r_i a\); with both exponents, they are \(b+r_i a,b+r_j a\), since the denominator exponent vanishes. Use these two independent integral linear coordinates. Their determinant is a fixed nonzero integer, so the transformed integer grid is a finite union of congruence classes modulo a fixed integer. On aligned square boxes the character sum factors into ordinary one-dimensional [Burgess sums](https://arxiv.org/abs/1711.10582) along fixed-step progressions (reduce each such progression to an interval by scaling in the finite field). This gives exponent \(1/4\) on each box.

## Primitive polygon error

Unfold \(\gcd(a,b)=1\) by Möbius inversion, truncating common divisors at \(p^\rho\) for a sufficiently small fixed \(\rho>0\). The discarded portion has \(O(T^2p^{-\rho})\) lattice points counted with multiplicity, since a common divisor \(d\) contributes \(O((T/d)^2)\) for \(d\le O(T)\). Homogeneity gives no extra character factor after dilation (the sum of the exponents is zero mod \(h\)). At each retained divisor, cover the polygon interior by a grid of boxes of side comparable to \((T/d)p^{-\rho}\); the boundary meets \(O(p^\rho)\) boxes and contributes \(O((T/d)^2p^{-\rho})\). The same estimate applies after the fixed linear change for a quadratic pair. Choose \(\rho\) small relative to \(\delta\), leaving a fixed positive margin above the relevant Burgess threshold in every interior box. The total sum of their areas is \(O((T/d)^2)\). Combining their power saving, summing the convergent \(d^{-2}\) weight, and absorbing the \(O(T)\) deleted-line points proves the claimed error. The principal mode is the exact unweighted \(A_p(T)\), so the arithmetic error does not depend on approximating the polygon's area.

Thus two directions of dependence coexist: the short-pencil events themselves are strongly correlated by the shared ray, while the quadratic labels at two neighboring slopes already become independent on that correlated event in the Burgess range.
