# Two exact wedge coupons with short factors, and why they cannot always share one

2026-12-10 · Gauss. This solves the fixed imaginary quadratic, rank-two factor problem left open by [the determinant-class theorem](EXACT-WEDGE-CLASS.md). It applies to the common lattice after the [primitive-contact ramification correction](PRIMITIVE_CONTACT.md), and uses the actual common chart norm of the [ordered overlap model](../absolute_ordered_overlap_budget_20_41_42_20261209/README.md). The bound is relative to the optimal **pair of short sections in the given reference metrics**. It does not estimate those metrics by the arithmetic data needed for Vojta, nor construct an absolute shtuka.

## Theorem

Fix an imaginary quadratic field \(K\). Let \(M\subset K^2\) be a full projective lattice over \(R=\mathcal O_K\), and let \(\|\cdot\|_*\) be the maximum of any finite nonempty family of positive Hermitian chart norms on \(\mathbb C^2\), already transported to the same frame. Define \(\lambda_1\) as the minimum nonzero norm, and \(\lambda_2\) as the least radius containing two \(K\)-independent vectors of \(M\).

There are four marked sections \(u_1,u_2,v_1,v_2\) such that
\[
 \|u_i\|_*\le C_K\lambda_1,\qquad \|v_i\|_*\le C_K\lambda_2,\qquad
 (u_1\wedge v_1,\ u_2\wedge v_2)=\det M.
\]
The last equality is of modules over \(R\); the two specified minors jointly pay the exact valuation at each finite prime. Their two factor norm products are each at most \(C_K^2\lambda_1\lambda_2\). No such field-only constant for the factor products works with three (or fewer) sections in general, even for a free primitive-contact lattice. Thus it is the simultaneous *factor product* budget that forces the fourth section, not the determinant class by itself.

## Keep both ideal classes of a short flag

Write the chart metrics as \(H_j>0\). Maximize \(\log\det H\) on their convex hull. For the maximizer \(H\), differentiation toward each \(H_j\) gives \(\operatorname{tr}(H^{-1}H_j)\le2\), hence \(H_j\le2H\). Thus \(\|x\|_H\le\|x\|_*\le\sqrt2\|x\|_H\). We may work with \(H\) and its minima, which are at most the original ones, at a fixed loss independent of the number or orientation of the charts.

Let \(L\) be the \(K\)-line of one shortest vector in the \(H\)-norm, and write \(A=M\cap L\), \(B=M/A\). Both are rank-one projective: \(A\) is saturated, and torsion-free rank-one modules over \(R\) identify with fractional ideals. Their exact sequence splits over \(R\) by projectivity (see [Conrad on ideal classes and relative integers](https://kconrad.math.uconn.edu/blurbs/gradnumthy/relativeintandidealclasses.pdf)). Fix once and for all an actual integral ideal representative for each class of \(K\). Use the representatives \(I,J\) of \(A,B\) to write a splitting
\[
 M=Ie\oplus Jf,\qquad e,f\in K^2 .
\]
If \(\mu(I)=\min_{a\in I\setminus0}|a|\), then \(\|e\|_H=\lambda_{1,H}/\mu(I)\). Let \(w\) be the complex orthogonal projection of \(f\) onto \(L_\mathbb C^\perp\). A vector of \(M\) outside \(L\) of norm at most \(\lambda_{2,H}\) exists, and its projection is \(bw\) for \(b\in J\setminus0\). Thus \(\|w\|_H\le\lambda_{2,H}/\mu(J)\).

Write \(f=w+\gamma e\), \(\gamma\in\mathbb C\). Replacing \(f\) by \(f+\alpha e\) preserves the integral splitting whenever \(\alpha\in IJ^{-1}\). Use the covering radius \(\mathcal R(IJ^{-1})\) of this fixed planar complex lattice to arrange \(|\gamma|\le\mathcal R(IJ^{-1})\). The new lift \(f'\) satisfies
\[
 \|f'\|_H\le \lambda_{2,H}
     \sqrt{\mu(J)^{-2}+\mathcal R(IJ^{-1})^2\mu(I)^{-2}} .
\]
This is why both ideals of the flag matter: arbitrary rational splitting in a badly tilted metric gives no such bound, and the determinant \(IJ\) alone does not recover the shear lattice \(IJ^{-1}\).

## Two cross minors suffice

For \(a\in I\setminus0\) call the primes of \((a)I^{-1}\) its deficient set. Pick \(a_1,a_2\) generating \(I\); their deficient sets are disjoint. Use CRT in \(J/\mathfrak pJ\) to pick \(b_1\in J\setminus0\) primitive at every deficiency prime of \(a_2\), and \(b_2\in J\setminus0\) primitive at every deficiency prime of \(a_1\). Then \((a_1b_1,a_2b_2)=IJ\): at a prime deficient for \(a_2\), the first product is primitive; at a prime deficient for \(a_1\), the second is; at any other prime it can happen that both \(b\)'s are deficient, so additionally require \(b_2\) primitive at every deficiency prime of \(b_1\). All these are finite compatible congruences. These four coefficients can be chosen once per pair \(I,J\), so their magnitudes cost only a fixed field constant. Set \(u_i=a_ie,\ v_i=b_i f'\) and apply the preceding bounds. Finiteness of the class group makes the constant effective: enumerate integral class representatives, choose generators and the indicated CRT elements, and use half the sum of lengths of a \(\mathbb Z\)-basis of \(IJ^{-1}\) as an explicit covering bound.

At extra marked finite primes one can require \(b_1,b_2\) primitive simultaneously, provided the marks concern the projected quotient ideal only; this changes the finite templates and therefore may change the constant. The theorem does not impose arbitrary residues on the full factors.

## Four are necessary on a free primitive-contact lattice

Take \(K=\mathbb Q(\sqrt{-29})\) and \(\mathfrak p=(3,\sqrt{-29}-1)\). Its conjugate is distinct; \(\mathfrak p\) is not principal since \(a^2+29b^2=3\) has no integer solution. Also \(x=2-5\sqrt{-29}\) generates \(\mathfrak p^6\): its norm is \(3^6\), and it is a unit at the conjugate prime. Write \(y=\bar x\). On \((\mathbb A_R^2,\{uv=0\})\) at \((x,y)\), the two supports are disjoint. The exact primitive-contact lattice, by the one-length enlargement at each of the two primes, is
\[
 M=\mathfrak p^5 e_1\ \oplus\ \bar{\mathfrak p}^5 e_2
\]
with both line ideals nonprincipal (each fifth power has inverse class to the same nontrivial class), yet \(\det M=(3^5)\) is principal. Replay of the norm, the two evaluations modulo 3 and the non-norm-3 assertion:
~~~python
assert 2**2 + 29*5**2 == 3**6
assert (2-5*1)%3 == 0 and (2-5*(-1))%3 != 0
assert all(a*a+29*b*b != 3 for a in range(-2,3) for b in range(-1,2))
~~~

Give the reference chart the Hermitian norm \(\|(z,w)\|_T^2=|z|^2+T^2|w|^2\). For large \(T\), \(\lambda_1=\mu(\mathfrak p^5)\), \(\lambda_2=T\mu(\bar{\mathfrak p}^5)\). Every vector outside the first line has norm at least \(\lambda_2\). Thus for any proposed fixed product loss \(C\), once \(T\) is large enough a nonzero wedge satisfying \(\|u\|_T\|v\|_T\le C\lambda_1\lambda_2\) uses exactly one vector inside the short line and one outside. With at most three sections, any two distinct eligible wedges share one of their factors. If it is the short factor, its first coordinate would have to generate \(\mathfrak p^5\) for the wedges jointly to generate \(\det M\). If it is the long factor, its second coordinate would have to generate \(\bar{\mathfrak p}^5\). Both are impossible. Even taking all three pairwise wedges cannot cure this under the individual product budget, as the third wedge either vanishes or uses two long factors.

## Next test and dependency ledger

This upgrades the two-minor repair from controlling wedge values to controlling their actual factors in rank two at a fixed imaginary quadratic field; it is uniform in the number of charts and their condition numbers. The construction uses the once-per-contact lattice and must be applied *after* any ramified pullback correction; it does not alter the \(e-1\) local defect. On the displayed example, the common determinant alone is exactly primitive but hides the two lowest-cost flag classes. For a further transfer, the falsifiable target is a Stepánov map that bounds the two reference successive minima (or their product) by the intended height budget. An estimate on the determinant line alone cannot bypass the four-factor obstruction. A second test is to maintain the paired flags when the ordinary/supersingular Frobenius arms change, before claiming descent on an absolute base.