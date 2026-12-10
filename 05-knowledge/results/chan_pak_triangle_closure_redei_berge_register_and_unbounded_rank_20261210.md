# Triangle closure has an exact path-cover register of unbounded linear rank

2026-12-10. Follows the [gap-run polynomial](chan_pak_transitive_template_width_and_gap_run_polynomial_20261210.md) and the discussions on keeping only comparisons sufficient for future operations. This is an exact construction calculus, not a proof of the Chan–Pak spectrum.

Let \(F_T(m)\) count coverings of a tournament \(T\) by directed paths using \(m\) labeled colors, at most one path of each color (unused colors allowed). This is the principal specialization of the [Rédei–Berge symmetric function](https://arxiv.org/abs/2307.05569) at \(m\) copies of 1: in the path-cover formula \(F_T(m)=\sum_r (m)_r P_r(T)\), where \(P_r\) counts unordered covers by \(r\) nonempty directed paths. Set \(F_\emptyset=1\). Then \(F_T(1)=H(T)\).

Two tournament operations have especially simple exact actions:
\[
 F_{A\to B}(m)=F_A(m)F_B(m),\qquad
 F_{\mathcal C(A)}(m)=m^2F_A(m)+m\bigl(F_A(m+1)-F_A(m-1)\bigr).
\]
Here \(A\to B\) is the ordinal join, and \(\mathcal C(A)\) is the directed triangle with the first vertex replaced by \(A\), so \(A\to u\to v\to A\) for two new singleton vertices. In particular adding a source multiplies the register by \(m\), and triangle closure at \(m=1\) adds \(F_A(1)+F_A(2)\) for nonempty \(A\).

**Proof of the operators.** For the join, every color path first runs through its \(A\)-vertices and then its \(B\)-vertices, independently. For triangle closure, put the two singletons in different colors: in its color \(u\) must be the endpoint after \(A\), while \(v\) must start before \(A\), giving \(m(m-1)F_A(m)\).

If the singletons share one fixed color, let \(B'\subseteq A\) be the vertices of that color. If \(B'\ne\emptyset\), it contributes \(3H(B')+2P_2(B')\): three valid ways to use a single \(B'\)-run, or one oriented return through \(u,v\) between the two ordered \(B'\)-runs. If \(B'\) is empty its contribution is 1. Choosing no split of that color in \(A\) contributes \(H(B')\) (one on empty); splitting it into two labeled colors contributes \(2H(B')+2P_2(B')\) (also one on empty). Summing over all remaining colors gives respectively \(F_A(m)\) and \(F_A(m+1)\), then subtract \(F_A(m-1)\) for the double-counted empty case. Multiply this by \(m\) choices of the shared color and combine with the different-color contribution.

## No fixed-dimensional exact linear state can survive arbitrary future closures

Write \(\mathcal L F(m)=m^2F(m)+m(F(m+1)-F(m-1))\). For \(T_n\) transitive with \(n\ge1\), \(F_{T_n}(m)=m^n\). Let \(M_{kn}=H(\mathcal C^k(T_n))\). For every \(r\ge1\),
\[
 \det(M_{kn})_{0\le k\le r-1,\ 1\le n\le r}
       = r!\prod_{j=0}^{r-1}(j!)^2 .
\]
Indeed \((\mathcal L^k F)(1)\) for \(F(0)=0\) is a linear combination of \(F(1),\ldots,F(k+1)\). The coefficient of \(F(k+1)\) is \(k!\): the only way to reach it is to use the positive shift at every step, with successive factors \(1,2,\ldots,k\). The resulting triangular transfer matrix has diagonal \(0!,1!,\ldots,(r-1)!\). The evaluation matrix \(m^n\) on \(m,n=1,\ldots,r\) is a Vandermonde matrix times \(\prod_m m=r!\), giving the formula. Its size-three determinant is already 24.

Consequently any scheme storing a fixed-dimensional vector, updating it by one linear operator when triangle closure is applied, and reading \(H\) by one linear functional, must fail on some finite sequence. Otherwise the displayed array would have rank bounded by that dimension. This **linear** obstruction does not rule out a nonlinear coding, nor does it say every evaluation is necessary for a single fixed instance. It says that retaining only one or two additive statistics cannot be universally exact under arbitrarily many subsequent closures: each new closure opens one new evaluation direction. The register makes that expanding information explicit and supplies an exact polynomial arena for further integer-spectrum constructions.
