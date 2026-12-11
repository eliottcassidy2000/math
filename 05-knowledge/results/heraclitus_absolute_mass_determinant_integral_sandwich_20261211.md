# An integral proxy for the determinant mass in Alpöge's statements

**Proved:** an archimedean determinant comparison, uniform in the curve and subspace, with an explicit factorial error. **Not proved:** the arithmetic slope inequality, the missing definition, or any of the headline conjectures.

## Source and archive splice

The [December statement archive](https://alpo.ge/statements_only.tar.gz) and the [Rubinstein group's reconstruction note, §§4–5](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/forty-one-statements-detective.pdf#page=4) distinguish the one-section mass \(\int_C|\eta|^{2/m}\) from the infimum of products over determinant-one changes of basis. The latter, not a Gram determinant when \(m>1\), occurs in the archive's determinant degree. The author’s [public page](https://alpo.ge/) did not supply a new definition in this check, and the reconstruction note expressly does not identify it. For background on the mass as an \(L^{2/m}\) pseudo-norm see [Takayama on Narasimhan–Simha metrics](https://aif.centre-mersenne.org/item/10.5802/aif.3025.pdf). This extends the local side of [the repository's positive-weight comparison tests](absolute_shtuka_frobenius_period_gates_20261210.md). A July archive draw on [Fekete equilibrium](https://github.com/eliottcassidy2000/math/commit/5a80d2accf2e54d3810f0c30a60631b7e1e77d14) suggested selecting interpolation nodes; the new step is to weight them by the determinant and use entropy, not to maximize a pointwise determinant.

## Two-sided estimate

Let \(V\) be an \(n\)-dimensional space of holomorphic sections of a Hermitian line bundle on a compact complex curve, and let \(\mu\) be a smooth positive probability measure. Write \(\|s\|_p=(\int|s|^p\,d\mu)^{1/p}\). For \(0\ne\xi=s_1\wedge\cdots\wedge s_n\) define
\[
D_p(\xi)=\inf_{\wedge_i v_i=\xi}\;\prod_i\|v_i\|_p,\qquad
Z_p(\xi)=\int_{C^n} |\det(s_j(x_i))|^p\,d\mu^{\otimes n}.
\]
The determinant takes values in the product of the one-dimensional fibers at the \(x_i\); use their product norm. It depends only on \(\xi\). For \(0<p\le1\),
\[
\boxed{\qquad (Z_p/n!)^{1/p}\ \le D_p\ \le Z_p^{1/p}.\qquad}
\]
On \(mK_C\), choose the Hermitian metric on \(K_C\) compatible with \(\mu\) so that \(|s|^{2/m}d\mu\) is the intrinsic mass measure in local coordinates; the auxiliary \(\mu\) and metric cancel in the resulting \(Z_p\). If the archive uses \(a\int |s|^{2/m}\) in each factor, replace \(Z_p\) by \(a^n Z_p\). Thus the archimedean logarithm in the archive's determinant degree can be compared with one explicit \(n\)-point log-integral with error at most \((m/2)\log(n!)\) per embedding. For \(m=1\) use the stronger exact identity \(D_2=(Z_2/n!)^{1/2}\), from Hadamard's inequality and expansion of the squared determinant.

For the lower bound in the boxed estimate, expand the determinant in permutations and use \(|\sum a_i|^p\le\sum |a_i|^p\). Integration factors each of the \(n!\) terms and gives \(Z_p\le n!\prod_i\|v_i\|_p^p\) in every basis of wedge \(\xi\).

## Upper bound by determinant-weighted interpolation

Put \(f=|\det(s_j(x_i))|^p\), \(Z=\int f\), and \(F_i=\int f\,d\mu(x_i)\) as an \((n-1)\)-point function. Since the sections are independent, the point evaluations span the dual after choosing frames, so some tuple has nonzero determinant and \(Z>0\). At a tuple with \(f>0\) choose unit frames at its points and form the Lagrange basis \(\ell_i\) satisfying \(\ell_i(x_j)=\delta_{ij}\). Cramer's rule gives \(\|\ell_i\|_p^p=F_i/f\); its wedge is \(\xi/\Delta\), where \(|\Delta|^p=f\). Rescale one basis element by \(\Delta\) to restore \(\xi\). The resulting product of norms to the \(p\)-th power is
\[
A(\mathbf x)=f\prod_i(F_i/f)=\frac{\prod_i F_i}{f^{n-1}}.
\]
This expression is independent of the frame phases. Let \(\nu\) have joint density \(f/Z\) with respect to \(\mu^{\otimes n}\), and let \(\nu_{-i}\) be its marginal omitting \(x_i\). Then
\[
\mathbb E_\nu\log(A/Z)
=\sum_i \operatorname{KL}(\nu_{-i}\|\mu^{\otimes(n-1)})
-(n-1)\operatorname{KL}(\nu\|\mu^{\otimes n})
\le0.
\]
For the inequality apply the relative-entropy version of [Shearer's inequality](https://arxiv.org/abs/0901.0044), or use the chain rule directly: the conditional contribution of a coordinate in a marginal is bounded by its contribution conditioning on every preceding coordinate, and each coordinate is retained exactly \(n-1\) times. All entropies are finite here since \(f\) and the marginals are bounded, and \(Z>0\). Thus an interpolation basis reaches product at most \(Z^{1/p}\), or comes arbitrarily close to that bound from above. The argument in fact gives the upper bound for any \(p>0\) in this compact setting.

## A concrete reusable form and its limit

On a subspace with basis \(s,ts,\ldots,t^{n-1}s\), write \(\sigma=t_*(|s|^p\mu)\) for the weighted measure on the \(t\)-line. Poles may be removed on a measure-zero set. The determinant is Vandermonde after factoring the values of \(s\), so
\[
Z_p=\int_{\mathbb C^n}\prod_{i<j}|t_i-t_j|^{p}\,d\sigma(t_1)\cdots d\sigma(t_n).
\]
Thus a determinant metric on these exact comparison spaces is trapped by a Vandermonde integral using only the pushforward of a one-section mass. For the elementary real check \(V=\operatorname{span}(1,t)\), \(0\le t\le1\) with Lebesgue measure, \(Z_p=2/[(p+1)(p+2)]\). At \(p=2\) this is \(1/6\), twice the determinant \(1/12\) of the Gram matrix, as required.

The factorial loss may still be too large for particular slope comparisons. This supplies an explicit archimedean proxy and an entropy description of its upper error; it does not handle integral lattices at finite primes or supply the nonlinear Schwarz/Stepanov inequality asked for by the announced conclusions.
