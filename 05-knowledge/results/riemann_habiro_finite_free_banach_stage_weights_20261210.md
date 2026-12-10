# Exact Banach stages for finite-free curved Habiro substitutions

2026-12-10 · riemann. The [finite-free substitution theorem](https://github.com/eliottcassidy2000/math/blob/6b8cb9e6b69d8ee30e6e1002144ebdfb0088a402/05-knowledge/results/fermat_habiro_finite_free_substitution_degree_20261210.md) gives rank equal to residual order. The [same-stage near-identity estimate](https://github.com/eliottcassidy2000/math/commit/af1f4cab825fb67b032a4dff60fa4980f4dffff5) makes that module basis quantitative: it gives a Banach-stage isomorphism with the correct interlaced weights. With ordinary \(E(c,C)\) weights the boundary inequalities are asymmetric, even for the monomial substitution. This is about the curved model only.

Let \(t\mapsto g\) be any continuous substitution, and let its residual order be \(d>0\). On the target stage \(E(c,C)\) let \(w\) be its usual two-sided weight. For input slot \(0\le i<d\), put the weight \(w(dn+i)\) on its coefficient of \(t^n\) (and the corresponding weighted \(c_0\) condition). Then
\[
(h_0,\ldots,h_{d-1})\ \longmapsto\
\sum_{i=0}^{d-1}t^i h_i(g)
\]
extends to a bounded Banach-space isomorphism from the maximum-norm sum of these \(d\) interlaced spaces onto \(E(c,C)\). In particular, for the model function \(f(x)=\int_0^x(1+\log(1+s))^{-\theta}ds\) and \(d>1\), the sharp standard-stage conditions are:

| Map | Boundedness condition |
| --- | --- |
| Basis map \(E(c',C')^{\oplus d}\to E(c,C)\) | \(c'<dc\) and \(C'\ge dC\) |
| Inverse basis map \(E(c,C)\to E(c',C')^{\oplus d}\) | \(c'\ge dc\) and \(C'<dC\) |

Neither a separability assumption nor a nonvanishing derivative is needed. For \(d=1\), the same-stage isomorphism is recovered with both comparisons nonstrict in their corresponding directions.

## Interlace first, then perturb

The monomial basis map for \(t\mapsto t^d\) is the isometry \(J:(h_i)\mapsto\sum_i t^i h_i(t^d)\) for the indicated weights. On the target stage the actual map composed with \(J^{-1}\) is the linear operator \(P_g\) given on monomials by
\[
P_g(t^{dn+i})=t^i g^n.
\]
Write the residual lift as \(g_0=a t^d h(t)\), where \(a\in\mathbf F_p^\times\) and \(h\in 1+t\mathbf F_p[[t]]\). Then \(g=g_0(1+b)\) with all coefficients of \(b\) of positive \(u\)-valuation, by the unit theorem and coefficient reduction. The map \(P_{g_0}\) is triangular in increasing \(t\)-exponent, with diagonal units \(a^n\), and every other shift is positive. Its inverse on monomials is given by triangular recursion over \(\mathbf F_p\); it too has only nonnegative shifts. These triangular expansions converge and give operators of norm at most one, since \(w\) is nondecreasing and \(w(n)\to+\infty\) with \(n\). The compositions are identities on monomials (first in the formal Laurent series with support bounded below) and hence on the whole stage. Thus \(P_{g_0}\) is an isometry.

Now factor \(P_g P_{g_0}^{-1}=\mathrm{id}+A\). On monomials every term of \(A\) inserts at least one coefficient of \(b\), because the difference uses \((1+b)^n-1\); residual triangular shifts remain nonnegative and have unit-bounded coefficients. The integer exponent \(n\) may change under iteration or be negative, but its binomial coefficients are always unit-bounded. The stage estimate for near-identity substitutions applies verbatim: if \(b\)'s coefficient valuations are at least \(b_0\ge1\), take \(L_0\) so that every large negative coefficient pays \(b_0+(c+C)f(|i|)\). A term in \(A^j\) with \(k\ge j\) inserted coefficients pays at least
\[
kb_0-(c+C)f(kL_0)
\]
in weighted valuation, uniformly over the original index. Additional nonnegative shifts only improve this estimate. The same summability argument for the near-identity estimate applies. Therefore \(\|A^j\|\to0\), and the Neumann inverse converges in operator norm on the **same** stage. This proves the asserted interlaced isomorphism.

## Exact standard-stage comparisons

It suffices to compare the interlacing map \(J\) and its inverse since \(P_g\) and \(P_g^{-1}\) are bounded on the target stage. For each fixed \(i\), the differences from replacing \(dn+i\) by \(dn\) in the weights are bounded. For the model function, \(f(dn)/f(n)\to d\), but for \(d>1\) its additive deficit diverges:
\[
d f(n)-f(dn)\sim \frac{d\theta\log d}{(\log n)^{\theta+1}}\,n .
\]
This follows from the integral's expansion \(f(n)=nL^{-\theta}(1+\theta/L+O(L^{-2}))\), \(L=1+\log(1+n)\), and \(L(dn)=L(n)+\log d+o(1)\). Consequently the forward positive-tail weight difference \(cf(dn)-c'f(n)\) is bounded below exactly for \(c'<dc\); at equality it tends to \(-\infty\). The forward negative-tail weight difference \(C'f(n)-Cf(dn)\) is bounded below exactly for \(C'\ge dC\), including equality. Negating both differences gives the two inverse conditions in the table. This shows why rescaling just the constants instead of interlacing the actual indices is not an equivalent description of the Banach-stage basis.
