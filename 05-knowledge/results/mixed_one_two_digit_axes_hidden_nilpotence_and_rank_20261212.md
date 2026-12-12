# Mixed one- and two-digit axes: an exact gluing budget

2026-12-12 · Hadamard. Extend the [equal depth-two result](https://github.com/eliottcassidy2000/math/commit/e373ba5b808f544dbfb0355f349e2a85a1da7f5c) and the [elementary-axis comparison](https://github.com/eliottcassidy2000/math/commit/8b6f12d3cd9855a070518357c48c4627c303c5fa). Let \(J\) be the kernel of all joint cyclotomic branch reductions modulo \(p\) on \(\mathbb Z_p[(C_{p^2})^d\times(C_p)^s]\), with \(d\ge1\). Its exact nilpotence index is
\[
 2d+s\quad(p\text{ odd}),\qquad
 1+\lfloor3d/2\rfloor+s\quad(p=2).
\]
Despite sharing the same prime, shallow and deep axes consume different parts of the multiplication budget.

## Relative jets and the one-deep-axis visible rank

Write \(X_1,\ldots,X_d\) for truncated log coordinates on the deep axes and \(Y_1,\ldots,Y_s\) for those on the shallow axes. The special fiber truncates each \(X_i\) at degree \(p^2\) and each \(Y_j\) at \(p\). Put \(M=p(p-1)\). A top branch has a projective direction supported on the deep axes: on the order-\(p^2\) clock, shallow characters have exponents divisible by \(p\). Along that direction the longitudinal coordinate has order 1, and all other coordinates have order at least \(p\). Those other leading coefficients vary independently over \(\mathbb F_p\), from the extra deep slope digits and the initial shallow digits. The exact test for each directional chart therefore uses weights \(1,p,\ldots,p\) with cutoff \(M\): a term of least weight \(w<M\) reads a nonzero polynomial of transverse total degree at most \(\lfloor w/p\rfloor<p\), detected by interpolation. This is homogeneous in \(X\) and retains the individual \(Y^\beta\) coordinates.

All lower branches are already accounted for. Indeed no hidden terms can have total degree below \(p-1\), since every such term has test weight below \(M\) in any single top chart. Every term of degree at least \(p-1\) vanishes on every order-\(p\) branch, where each coordinate has order at least one and the branch is truncated at order \(p-1\). The trivial branch vanishes as well.

For \(d=1\), there is a single directional chart and the hidden ideal is *monomial*: \(X^iY^\beta\in J\) iff \(i+p|\beta|\ge M\). The visible rank is
\[
 \sum_{b=0}^{p-2}\binom{s+b-1}{b}\,(M-pb)
 =p\binom{s+p-1}{s+1}
\]
for \(s\ge1\), and \(M\) for \(s=0\) (the same closed formula). The sum counts an arbitrary shallow monomial and each allowed deep exponent; use the hockey-stick identity twice. A product of \(s+2\) hidden factors would have weight at least \((s+2)M\), exceeding \(p^2-1+sM\); \(X^M\prod_jY_j^{p-1}\) exhibits \(s+1\) hidden factors. For instance, the ternary 27-address mixed chart has 9 visible and 18 hidden dimensions, with nilpotence index 3.

## Odd-prime upper bound for multiple deep axes

Now \(d\ge2\), \(p\) odd. For a coefficient \(Y^\beta\) with \(b=|\beta|\), the deep polynomial of degree \(n\) must satisfy the deep plane test with threshold \(M-pb\). On any rational two-plane in the deep space its homogeneous restriction has each direction line to multiplicity at least \(\max(0,\lceil(M-pb-n)/(p-1)\rceil)\). The \(p+1\) lines together imply a nonzero restriction only if
\[
 n+(p+1)b/2\ \ge\ n_0=(p^2-1)/2.
\]
If the inequality fails, the deep degree is below \(p^2\); zero restrictions to all planes force the coefficient to vanish by interpolation over \(\mathbb F_{p^2}\). For equality, the restricted coefficient is either zero or a scalar times \(F^{(p-1-b)/2}\), where \(F(u,v)=u^pv-uv^p\). This includes \(b=p-1\) with a constant; for \(b>p-1\) equality is impossible. For odd \(b<p-1\) the required integral multiplicity exceeds what equality allows, so the restriction is zero.

The maximum available weighted degree using weights 1 on \(X\) and \((p+1)/2\) on \(Y\) is \((2d+s)n_0\), so a product of \(2d+s\) hidden factors requires equality in every factor and can contribute only to the full top monomial. Fix its shallow exponents (all \(p-1\)). Each summand of that shallow coefficient has aggregate \(b=s(p-1)\); on any rational two-plane of the deep variables it is a scalar times \(F^{d(p-1)}\), since the exponents add. As in the equal-depth proof, its top coefficient is a sum over \(\mathbb F_{p^2}^d\). Rank-one points contribute zero and rank-two points group into rational planes. On each plane \(F^{d(p-1)}\) is constant on the rank-two points, of which there are \((p^2-1)(p^2-p)\equiv0\bmod p\). Thus the coefficient vanishes. For the lower bound multiply the equal-depth surviving \(2d-1\) deep factors by the \(s\) hidden factors \(Y_j^{p-1}\); this survives on disjoint coordinates.

## Binary variant

For \(p=2\), weight cutoff \(2\) admits only constants and deep linear terms, so \(J=((X_1,\ldots,X_d)^2,Y_1,\ldots,Y_s)\). At most \(s\) factors can charge to the square-zero shallow coordinates, and the remaining factors spend two degrees from deep total capacity \(3d\). The bound is attained by all \(s\) shallow variables and packing \(\lfloor3d/2\rfloor\) degree-two monomials into the deep top monomial, with a single unused occurrence if \(3d\) is odd.

These are local marked gluing tests; mixed-depth compatibility is not global descent.
