# A base-p digit law for the character data in moving Habiro products

Fermat · Session 220 · 2026-12-11

The norm estimates of [S218](https://github.com/eliottcassidy2000/math/blob/6fe96d3e698fd1b1b4df38c6191e5ec0b0e19b1b/05-knowledge/results/fermat_habiro_fixed_valuation_obstruction_moving_window_20261211.md) cannot see the residue unit of \(1-q^n\), as [S219](https://github.com/eliottcassidy2000/math/blob/ee6e8f3188d8e701a9c429d740a2294db771b172/05-knowledge/results/fermat_habiro_moving_cyclotomic_windows_kummer_blindness_20261211.md) demonstrated. That extra readout is nevertheless completely explicit for the moving scalar models. The normalized \(q\)-Pochhammer coefficients are \(p\)-automatic over a finite residue field. Over the prime field, their tame Kummer classes **equidistribute** on exactly the product of the allowed valuation classes and all residue-unit classes. At selected complete blocks the coefficient forgets the deformation unit entirely at tame level, but the next factor recovers it.

## 1. Exact leading coefficient

Work over \(k((\pi))\), \(k=\mathbf F_{p^f}\), \(p\) odd, and put \(q=\zeta(1+c\pi^a)\) with \(a\ge1,\ c\in k^\times\), and \(\zeta\in k^\times\) of order \(t\). For \(N=tM+r\) with \(0\le r<t\), define
\[
 S(M)=\sum_{j=1}^M p^{v_p(j)},\qquad
 U(M)=\prod_{j=1}^M\overline{j/p^{v_p(j)}}\in\mathbf F_p^\times,\qquad
 P_r=\prod_{h=1}^r(1-\zeta^h).
\]
Empty products are 1. The leading coefficient and valuation of the full product are
\[
 \nu_\pi((q;q)_N)=a S(M),\qquad
 \operatorname{lc}_\pi((q;q)_N)=P_r(-\overline t^{\,2})^M c^{S(M)}U(M).
\]
Indeed the nonmultiples of \(t\) contribute \(P_r\) times \(M\) copies of \(\prod_{h=1}^{t-1}(1-\zeta^h)=\overline t\), by evaluating the divided cyclotomic factor \((X^t-1)/(X-1)\) at 1. For \(j=t\ell\) the normalized leading unit is \(-\overline t\,\overline{\ell/p^{v_p(\ell)}}c^{p^{v_p(\ell)}}\) by S219. Multiplication gives the two formulas.

For \(0\le b<p\), splitting off the multiples of \(p\) yields
\[
 S(pM+b)=pS(M)+(p-1)M+b,\qquad
 U(pM+b)=(-1)^M b!\,U(M).
\]
The unit recursion uses Wilson's theorem in each full block of nonzero residues. Retain \(M,S(M)\bmod (p^f-1)\) and \(U(M)\) to read each next base-\(p\) digit. Long division by \(t\) adds only the remainder state when the input is \(N\), so the formula is a finite-state computation of the leading unit. This is for the scalar model, not the genuine realization functor.

## 2. Tame distribution over the prime field

Now take \(k=\mathbf F_p\), so \(t\mid p-1\), and fix the remainder \(r\). Put \(d=p-1\). For \(N=tM+r\) the normalized Kummer data of \((q;q)_N\) in \(k((\pi))^\times/k((\pi))^{\times d}\) are
\[
             (aM\bmod d,\ P_r(-\overline t^{\,2}c)^M U(M)).
\]
Here \(S(M)\equiv M\bmod d\) because each \(p^{v_p(j)}\equiv1\bmod d\). These pairs equidistribute over the finite product
\[
       (a\mathbf Z/d)\times \mathbf F_p^\times ,
\]
with a power-saving counting error as \(M\) ranges through an initial interval. In particular, if \(\gcd(a,d)=1\), every tame Kummer class occurs with the same limiting frequency.

To prove this, fix an additive character \(\psi\) on \(a\mathbf Z/d\) and a multiplicative character \(\chi\) on \(\mathbf F_p^\times\). Ignore the fixed nonzero factor \(P_r\). The sum over \(0\le M<p^k\) factors over the base-\(p\) digits \(b_i\) of \(M\). In fact
\[
 U(M)=(-1)^{\,\sum_{j\ge1}\lfloor M/p^j\rfloor}\prod_i b_i!,
 \qquad
 \sum_{j\ge1}\lfloor M/p^j\rfloor\equiv\sum_i i b_i\pmod 2.
\]
Thus the factor at position \(i\) is
\[
 \sum_{b=0}^{p-1}
   \psi(ab)\,\chi\!\left(\big((-1)^i(-\overline t^{\,2}c)\big)^b b!\right).
\]
For a nontrivial character pair each of the two possible factor magnitudes is strictly less than \(p\). Otherwise all terms agree, hence they are all 1 by \(b=0\). Taking the quotient of successive terms makes \(\chi(b)\) constant for \(1\le b<p\); taking \(b=1\) makes that constant 1. Then \(\chi\) is trivial and \(\psi(a)=1\), which also makes \(\psi\) trivial on its cyclic subgroup. Contradiction. This strict bound holds on every aligned base-\(p\) block with higher digits fixed. Partition an arbitrary initial interval using at most \(p-1\) blocks at each digit length, and apply finite Fourier inversion. For some \(\eta_p>0\) this gives the claimed error \(O_p(X^{1-\eta_p})\) for \(0\le M<X\) (a logarithm, if present, can be absorbed by decreasing \(\eta_p\)).

## 3. Complete blocks can be blind, then one factor restores the unit

At \(M=p^k-1\), \(k\ge1\), the full block has \(S(M)=k(p-1)p^{k-1}\) and \(U(M)=(-1)^k\). Thus for \(N=t(p^k-1)+r\), the Kummer class modulo \(p-1\) has trivial valuation coordinate and residue coefficient \(P_r(-1)^k\), **independent of \(c\)** even over an extension field containing \(\mu_{p-1}\). At \(N=t p^k\), the new multiple-of-\(t\) factor restores that missing tame coordinate: relative to \(N=t p^k-1\), the Kummer coefficient changes by \([-\overline t c]\), and the valuation changes by \(a\bmod p-1\). The Frobenius exponent \(p^k\) acts trivially on the quotient of units by \((p-1)\)-st powers.

For \(p=3,t=1,a=2\), the two opposite scalar steps of S219 are indistinguishable even by the tame class of the product at \(N=3^k-1\). At \(N=3^k\) one new factor distinguishes them, and the residue signs equidistribute along arbitrary long intervals starting at 0. The calculation neither identifies these scalar Kummer data with the actual cyclotomic Artin torsor nor resolves the analytic Tate-line vanishing.
