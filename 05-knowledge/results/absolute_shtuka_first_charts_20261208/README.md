# An absolute-shtuka test bench: classify two polynomial Frobenius charts

This is an elementary comparison calculation, not a construction of a shtuka in Gestalten. Its purpose is to make “compatible at all primes” precise in a small situation, then expose what is still lost at the real place.

Scholze's [Geometry and Higher Category Theory, Lectures IX and XIII](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf) constructs a Gestalt of Berkovich motives with norm-rescaling flow, whose characteristic-\(p\) locus has a Frobenius identification at time \(\log p\); Lecture IX explicitly stops short of the desired shtuka theory. Lecture XIII proposes a concrete 1-affine, 0-proper cover of the motivic Gestalt, whose Čech nerve would govern comparisons. [Scholze's account of the missing global tilting operation](https://mathoverflow.net/a/508426) is also relevant. The cyclotomic chart below is inspired by the [Habiro ring of a number field](https://arxiv.org/abs/2412.04241) and [Wagner's q-Hodge complexes](https://arxiv.org/abs/2510.04782), not identified with either motivic framework.

Let \(t=q-1\), \(\psi_m f(q)=f(q^m)\), \([m]_q=(q^m-1)/(q-1)\). On \(\mathbb Z[q]\) the \(\psi_m\)'s form a multiplicative monoid action; they extend continuously to the ordinary Habiro completion because each \(1-q^j\) divides \(1-q^{mj}\), so every defining product ideal is preserved. At prime \(p\), polynomial reduction gives the Frobenius mod \(p\). A semilinear chart is a matrix \(F_m\) satisfying \(F_{mn}=F_m\psi_m(F_n)\), invertible after removing its determinant divisor. It has independent source and target frames; the square relation means the two orders of transport agree, not just their valuations.

## 1. Rank one: commutation forces coherent Tate weights

With one prime leg, \(F_p=[p]_q\) is the basic model: the coboundary identity \([mn]_q=[m]_q\psi_m([n]_q)\) gives all transports. Off \(q=1\) it is a frame ratio; integrally that frame cannot be treated as a unit.

More generally fix a positive tame conductor \(N\). Work with primes \(p\nmid N\). Suppose each scalar transport \(F_p\) is rational, nonzero, and, apart from a constant, its zeros and poles are supported on the cyclotomic factors \(\Phi_{dp^j}\) with \(d\mid N,\ j\ge0\), with finite support for each \(p\). Then all compatible transports have the form
\[
 F_p=c_p\prod_{d\mid N}\Phi_{dp}^{w_d}
      =c_p\,\psi_p(F)/F,\qquad F=\prod_{d\mid N}\Phi_d^{w_d}.
\]
To see this, for distinct \(p,\ell\nmid N\) compare \(F_p\psi_p F_\ell=F_\ell\psi_\ell F_p\). Pullback of a factor of conductor prime to \(p\) produces the initial factor and its conductor-times-\(p\) factor. The exponent at \(dp\) forces the exponent of \(\Phi_d\) in \(F_\ell\) to be zero. At \(dp^j\ell\) with \(j\ge2\) there is only the contribution from \(\Phi_{dp^j}\) in \(F_p\) on one side, so that exponent is zero. At \(dp\ell\) the two sides equate the remaining exponents. Constants \(c_p\) are unconstrained, extending completely multiplicatively. Thus higher prime-power poles in a one-prime-only support prescription cannot be added independently. The common tame weight survives the quotient, not separately chosen local degrees.

## 2. Rank two: a full classification of integral extension entries

Consider all polynomial transports over \(\mathbb Z[q]\) with
\[
 F_p(q)=
 \begin{pmatrix}1&b_p(q)\\0&[p]_q\end{pmatrix}.
\]
Up to a single global change of frame \(G=\left(\begin{smallmatrix}1&h(q)\\0&1\end{smallmatrix}\right)\), \(h\in\mathbb Z[q]\), the solutions are exactly and uniquely labelled by independent integers \(c_p\) for the primes:
\[
 b_p(q)=c_p(q^p-1)
 \quad\text{in the normal frame.}
\]
For composite indices the \(c_m\)'s are completely additive, not multiplicative. Here is the classification, including the divisorial issue.

Divide the off-diagonal by \(q^p-1\), writing \(B_p=b_p/(q^p-1)\). The exchange condition is
\[
 B_p+\psi_p B_\ell=B_\ell+\psi_\ell B_p.
\]
The gauge changes \(B_p\) by \(\psi_p(h/t)-h/t\). The \(B_p\)'s have simple poles only at \(p\)-th roots. Let \(r_p(\zeta)\) denote the residue measured by \((q-\zeta)B_p(q)/\zeta\).
1. At a primitive \(p\ell\)-th root \(\eta\), comparing the pulled-back residues gives \(r_\ell(\eta^p)/p=r_p(\eta^\ell)/\ell\). The two primitive roots can vary independently by CRT. Thus \(p\,r_p(\zeta)=C\) for every nontrivial \(p\)-th root and all primes.
2. At a nontrivial \(p\)-th root the equation gives \(C/p+r_\ell(1)/p=C/(p\ell)\), so \(r_\ell(1)=C(1/\ell-1)\). The integer \(C=b_2(-1)\) (or use the fact that \(b_p(\zeta)\) is a rational algebraic integer if working away from 2).
3. All these principal parts are exactly those of \(\psi_p(C/t)-C/t\). Subtract that global shear. The remaining \(B_p\) is a polynomial, integral since the canceled denominator was monic.
4. On zero-constant polynomials, send the basis element \(q^n\), \(n\ge1\), to \(\prod_\ell X_\ell^{v_\ell(n)}\). This is an additive-group identification with the polynomial ring over \(\mathbb Z\) in the prime variables, and \(\psi_p\) is multiplication by \(X_p\). The cocycle relation is \((1-X_\ell)B_p=(1-X_p)B_\ell\). Division by the distinct prime elements \(1-X_p\) shows that the nonconstant-in-\(q\) terms are one common coboundary. The constant-in-\(q\) terms are the \(c_p\)'s. No shear changes those normal-form constants, since differences of polynomial pullbacks have zero constant term, and a constant numerator over \(t\) would reintroduce poles.

Thus the two-prime squares do real work: they force all residue corrections to come from one global frame. Yet the category left over still has one independent additive coefficient per prime. This is the exact extent of the polynomial calculation; it is not a computation of Ext in the Habiro or Gestalt categories.

## 3. The fixed archimedean frame fails already on two primes

On \(q\ne1\), trivialize the Tate line via \(\operatorname{diag}(1,t^{-1})\), so the normal-form prime transport becomes the constant unipotent shear \(U(c_p)\). If one now demands that these matrices be interpolated in this *fixed* frame by a continuous additive unipotent flow \(U(a(s))\) for \(s\ge0\) at times \(s=\log p\), then continuity and the group law give \(a(s)=\kappa s\). In particular \(c_2/c_3=\log2/\log3\) for a nonzero flow, impossible with integral (or rational) \(c_p\). Hence the only such integral extension with this fixed-frame interpolation is split. This does not rule out a changing common frame, nontrivial base flow, or nonconstant coefficients in the actual Gestalt. It says that retaining independent finite-prime clocks and then asking for an unchanged archimedean comparison cannot be the desired bridge.

A next test of a proposed absolute shtuka is therefore concrete: exhibit a change of comparison chart that realizes a nonsplit rank-two object, retains the finite-prime modifications, and really produces a continuous real flow. Then one must prove its descent and motivic realization, and in particular a trace/degree/positivity comparison strong enough for the intended arithmetic applications. The existence of a vector bundle with formal prime transports would not by itself imply effective abc, Vojta, or an extended Riemann hypothesis.
