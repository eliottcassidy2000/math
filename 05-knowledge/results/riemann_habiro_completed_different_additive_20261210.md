# The completed different of a curved Habiro substitution

2026-12-10 · riemann. The [finite-free curved substitution theorem](https://github.com/eliottcassidy2000/math/commit/6b8cb9e6b69d8ee30e6e1002144ebdfb0088a402) separates the generic rank from whether the residue map is separable. Passing to the completed bounded-coefficient field gives an exact integral invariant: the \(u\)-adic different is measured by the valuation of the **actual** derivative, even when the residue extension is inseparable. This is a statement about the ordinary completion of the model's scalar field, not about the curved algebra being a field or about Scholze's chart.

Let \(g\) define a continuous étale curved substitution, with normalized nonzero residue \(g_0(t)\) of positive order \(d\). Thus \(g'\ne0\), and \(g\) has coefficientwise minimum \(u\)-valuation zero. Put \(s=g(t)\) and use the completed fields and their \(u\)-adic valuation rings
\[
L=\mathbf F_p((t))((u)),\qquad M=\mathbf F_p((s))((u)),\qquad
B=\mathbf F_p((t))[[u]],\qquad A=\mathbf F_p((s))[[u]] .
\]
The embedding uses the actual \(s=g(t)\) on the right. The residue of \(s\) in \(B\) is \(g_0(t)\), and \(u\) is a common uniformizer. Normalize \(v(u)=1\), and write \(\tau=v(g')\). Then
\[
[L:M]=d,\quad e(L/M)=1,\quad
\mathfrak D_{B/A}=(u^\tau),\quad
\operatorname{Tr}_{L/M}(B)=u^\tau A,\quad
v_M(\operatorname{disc}(B/A))=d\tau .
\]
Here the residue degree is \(d\), including any inseparable part.

## Why the derivative computes the completed different

In the residue field, \(1,t,\ldots,t^{d-1}\) is a basis over \(\mathbf F_p((g_0(t)))\): the leading \(t\)-orders of \(t^i g_0(t)^n\) are \(dn+i\), so triangular recursion expands every series. Lift this basis one \(u\)-digit at a time. Completeness gives \(B=A[t]\) free on the same basis, and reduction plus division by \(u\) proves independence. Write \(P(s,T)\in A[T]\) for the monic minimal polynomial of \(t\).

Differentiate \(P(g(t),t)=0\) with respect to \(t\) fixing \(u\). Termwise differentiation and the chain rule hold on the completed rings: for each \(u\)-digit the coefficients are ordinary formal Laurent series, and \(g_0(t)\) has positive order. It follows that
\[
P_T(g(t),t)=-P_s(g(t),t)\,g'(t).
\]
The multiplier \(P_s(g(t),t)\) is a unit in \(B\), even when \(g_0'(t)=0\). To see this, in the residue field treat \(s\) as an independent variable. The residue polynomial \(\overline P(s,T)\) is the monic minimal polynomial over \(\mathbf F_p((s))\) for \(s=g_0(T)\). Its coefficients lie in \(\mathbf F_p[[s]]\) and at \(s=0\) it becomes \(T^d\): the \(t\)-adic integer ring is free on the same basis over \(\mathbf F_p[[s]]\), and reduction modulo \(s\) makes \(t\) nilpotent of index \(d\). Since \(\overline P(g_0(T),T)=0\), in \(\mathbf F_p[[s,T]]\) it factors as
\[
\overline P(s,T)=(g_0(T)-s)U(s,T),\qquad
U(0,T)=T^d/g_0(T).
\]
The latter series is a unit, and differentiating at \(s=g_0(T)\) gives \(\overline P_s(g_0(T),T)=-U(g_0(T),T)\ne0\). This proves the unit multiplier claim.

The [monogenic trace-dual formula](https://pub.math.leidenuniv.nl/~smitbde/papers/1997-desmit-different.pdf#page=3) gives \(B^\vee=P_T(g(t),t)^{-1}B\), hence the different exponent is \(\tau\). It also gives \(\operatorname{Tr}(B^\vee)=A\): for a monic separable polynomial of degree \(d\), the trace of \(t^{d-1}/P_T\) is 1 by the Lagrange interpolation identity on its roots. As \(P_T\) is \(u^\tau\) times a unit, \(\operatorname{Tr}(B)=u^\tau A\). Finally the norm of \((u^\tau)\) is \((u^{d\tau})\), since \(u\) belongs to the base and the degree is \(d\). Thus the trace-one element of the generic cover after inverting \(u\) need not be integral in the completed valuation ring, despite the curve-level map being étale.

## Additive covers and their intermediate differents

For an additive \(B_0(T)=T^{p^e}+\cdots+a_0T\) with positive-valued lower coefficients and \(a_0\ne0\), write \(Q=p^e\). The first formulas give different exponent \(v_u(a_0)\) and discriminant exponent \(Qv_u(a_0)\). After adjoining the constants splitting its additive kernel \(W\), consider the intermediate coordinate \(P_U(t)=\prod_{z\in U}(t-z)\) for a subspace \(U\subset W\). Its residue is \(t^{|U|}\), and its derivative is the constant \(\prod_{z\in U\setminus0}(-z)\). In the normalized valuation of the split constants, the different of the first step has exponent
\[
d_U=\sum_{z\in U\setminus0}v(z).
\]
The complementary step has exponent \(d_W-d_U\), by transitivity and ramification index one in both steps. These numbers also describe the integral trace ideals at each step. In the split \(T^Q+uT\) example all nonzero elements of \(W\) have valuation one after setting \(a^{Q-1}=-u\) and \(v_a(a)=1\); the two exponents are therefore \(|U|-1\) and \(Q-|U|\).

For the full [affine semilinear Galois closure](https://github.com/eliottcassidy2000/math/commit/3ced688fa084dc94086ea8fa72b63d53ac5ccef4) of \(T^Q+uT\), the completed field is \(\mathbf F_Q((t))((a))\). The constant step over \(M\) has residue extension of degree \(e\) and tame index \(Q-1\), with different exponent \(Q-2\); the translation step has index one and different \(Q-1\). The total different exponent is \(2Q-3\). In this example all the nontrivial inertia elements have ordinary displacement index one: translations visibly move \(t\) by a nonzero multiple of \(a\), and nontrivial tame scalings move \(a\) by that valuation. Indeed inertia fixes the residue field, so all its displacements have valuation at least one. Thus the sum of these ordinary displacement indices is \(Q(Q-1)-1\), different from \(2Q-3\) for \(Q>2\). This is a concrete illustration of why the simple perfect-residue ramification formula cannot be applied indiscriminately to this inseparable-residue tower.
