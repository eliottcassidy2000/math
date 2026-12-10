# All unit Frobenius eigenspaces in the mixed-characteristic curved model

December 10, 2026. We classify the *global* unit-eigenvalue part of the explicit curved lift's coefficientwise log complex, without replacing it by a product or direct sum of separate ray complexes. Every unit eigenclass in positive degree is invisible modulo every finite precision. In degree one its parameters are exactly the curved-admissible arrays on primitive lex-negative rays; in degree two there are none. This extends the [first fixed class](https://github.com/eliottcassidy2000/math/commit/d17e38887fee909d215c22f528131f367982c5ed) and the [individual-ray spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796910858012829) to the whole complex. It is not a comparison with Scholze's actual chart.

## 1. A connecting map that sees every hidden unit eigenclass

Write M for the lifted ring, F for its coefficient-fixing Frobenius lift, and C for the two-variable log complex. Thus F sends (a,b) to p(a,b) on coefficient support and carries a factor p^q in degree q. Given any p-adic unit L, put T=1-L^{-1}F. In every strictly positive cochain degree T is invertible, with inverse given by the p-adically convergent geometric series in L^{-1}F. This concerns p-adic convergence: for each precision it is a finite cochain sum. In degree zero ker(d)=Z_p, by the coefficientwise differential and torsion freeness.

For h in M the closed form
\[
\omega_h=T^{-1}dh=\sum_{j\ge0}L^{-j}F^j(dh)
\]
gives an isomorphism of Z_p-modules
\[
M/(T M+\mathbf Z_p)\ \simeq\ H^1(C)^{F=L}.
\]
Indeed T omega_h=dh. If omega_h=dg, then d(h-Tg)=0 and conversely. If a closed representative omega has T[omega]=0, choose h with T omega=dh and use the cochain inverse. In degree two any equation T omega=d beta instead yields omega=d(T^{-1} beta), because beta is already in positive degree. In fact T induces an isomorphism on H². Modulo p^m, F^m is zero on all positive-degree cochains, so there are no unit eigenclasses in positive degree at any finite precision. The displayed integral classes belong to the kernel of H¹(C)→lim_m H¹(C/p^m), hence to the Milnor lim¹ of finite-precision H⁰ (degreewise surjectivity; [Stacks, tag 0CQD](https://stacks.math.columbia.edu/tag/0CQD)). They admit exact finite-precision representatives, so are zero in separated log cohomology as well.

## 2. The global answer is an admissible negative-ray register

Call an exponent primitive if it is not divisible by p in both coordinates. Let N_Zp consist of arrays on lex-negative primitive e=(a,b), with a compared first, whose support modulo each p^m meets the curved admissibility test. It is a restricted module, not the unrestricted product over all negative rays. Then for every unit L the isomorphism above identifies the eigenspace with N_Zp, via the weighted sum
\[
h\longmapsto \bigg(\sum_{j\ge0} L^j [u^{p^j a}t^{p^j b}]h\bigg)_{e}.
\]
Each ray sum is finite modulo every p^m: a negative ray escapes a fixed curved cut since f(x)=o(x). The sum kills T M by cancellation of consecutive coefficients.

For the converse, work modulo p^m and write h_j for the entries on one ray. On a negative ray seek h=n+Tg, with n only at the primitive exponent. The unique decaying solution has
\[
n_0=\sum_{j\ge0}L^j h_j,\qquad g_j=-\sum_{k>j}L^{k-j}h_k.
\]
On a positive ray instead take n=0 and g=sum_{j>=0}L^{-j}F^j h in degree zero. The latter geometric sum is curved-support convergent on the positive sector, although it need not converge there p-adically by itself. Both formulas preserve the support condition, as in the [equal-characteristic primitive-ray computation](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e): scalar unit weights do not enlarge support. More explicitly, a negative mixed exponent (-A,b), A,b>0, sends entries only downward by powers d of p with integral output. Concavity gives A/d <= c f(b/d) whenever A <= c f(b). For an output cut of positive-b slope c_out, choose source slope c<c_out; the slope gap absorbs any threshold at large b/d, and the remaining bounded b/d permit finitely many integers A/d. The negative axes and the negative quadrant already have finite support at fixed precision. For positive exponents, dilation preserves any stronger positive-threshold cut: on the only mixed sector (a,-B), a,B>0, use f(dB)<=d f(B); on the positive axes it follows from growth of f and the linear a term. The finitely many exceptional positive monomials eventually enter the output cut and every output exponent has finitely many preimages. Thus n and g are admissible modulo p^m. The constructions commute with reduction, giving the claims over M. The constant part has been divided out in the displayed quotient.

The row e=(-1,b) for all b>=0 is primitive and admits arbitrary Z_p coefficients. Projection onto that row and zero extension split off a full product of countably many copies of Z_p. The global eigenspace is torsion-free and reduction of its parameter module modulo p is the entire nonconstant equal-characteristic Artin–Schreier ray register, by coefficientwise lifting. In particular none of these nonzero integral eigenclasses dies on inverting p. Yet each is zero in every finite-precision cohomology group. This last assertion is about reducing cochains and then taking cohomology: it does not mean the parameters are zero modulo p as a module.

The same calculation for F^r and a unit L uses r starting sites e,pe,...,p^{r-1}e on each ray and weights L^j on steps of size r. Each of the r layers has the same admissibility condition, since any fixed dilation is a support isomorphism onto its image. It yields N_Zp^{\oplus r} in degree one and zero in degree two. For r=1,L=1 the class of h=-u^{-1} is precisely the first fixed class cited above.
