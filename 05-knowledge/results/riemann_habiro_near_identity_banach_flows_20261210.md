# Near-identity curved Habiro substitutions act on each Banach stage

2026-12-10 · riemann. The [curved Habiro unit and substitution theorem](https://github.com/eliottcassidy2000/math/commit/12b84a26bcc6b9f239c200363055475655052a6a) classifies continuous substitutions, and the [stage norm estimate](https://github.com/eliottcassidy2000/math/commit/5bbe2de10f032c3d871e7a1149ac3374759c2e7c) shows why general multiplication cannot be done at a fixed stage. A near-identity substitution behaves differently: it and all of its \(p\)-adic iterates are bounded **linear operators on each same stage**. There is a quantitative operator-norm modulus, not just a pointwise Neumann inverse. All claims concern the curved model.

Let \(R\) be the curved ring over \(K=\mathbf F_p((u))\), \(|u|=\rho<1\), and let \(E(c,C)\) use weights \(w(n)=cf(n)\) for \(n\ge0\) and \(w(n)=-Cf(-n)\) otherwise. Here \(f\) is the model's nonnegative increasing concave sublinear function with \(f(0)=0\). Choose \(b\in R\), \(b\ne0\), whose coefficients all have valuation at least \(d\ge1\). Let \(S\) be substitution \(t\mapsto t(1+b)\), and \(T=S-\mathrm{id}\). For each fixed stage, \(T\) extends to a bounded operator on that stage and
\[
\|T^j\|_{E(c,C)\to E(c,C)}\ \le\ \rho^{dj-o(j)}.
\]
The \(o(j)\) is stage- and \(b\)-dependent. In particular its spectral radius on that stage is at most \(\rho^d\), sharp already for \(b=u^d\) by testing the vector \(t\).

## Bounding index motion uniformly in the starting exponent

Put \(\gamma=c+C\). For every integer starting exponent \(n\), a shift \(i\ge0\) cannot reduce the weight, while a shift \(i<0\) loses at most \(\gamma f(|i|)\). On one side of zero this is subadditivity of \(f\); across zero the loss is the sum of one positive and one negative weight, each bounded by its coefficient times \(f(|i|)\). Thus unlike an estimate for \(T^j(t)\) alone, this bound is independent of the exponent input to the substitution.

Choose \(L_0\) so large that the coefficient \(b_{-i}\) for \(i>L_0\) pays valuation at least \(d+\gamma f(i)\). This follows from membership of \(b\) in all stronger negative cutoffs. In the iterative expansion of \(T^j(t^n)\), every term uses at least \(j\) factors of \(b\), since
\[
T(t^n)=t^n\big((1+b)^n-1\big)
\]
has no term of degree zero in \(b\), for negative as well as nonnegative \(n\). A term with \(k\) factors has weight-adjusted valuation relative to \(t^n\) at least
\[
dk-\gamma f(kL_0).
\]
Indeed the negative indices of magnitude at most \(L_0\) sum to at most \(kL_0\); by subadditivity the remaining individual losses are paid by the corresponding large-negative coefficients. Positive shifts only help. Integral binomial coefficients cost no valuation.

The estimates pass to all coefficient sums by the ultrametric inequality. One can justify the expansion coefficientwise in the \(u\)-adic bounded-coefficient subfield: any fixed \(u\)-depth sees only finitely many factor counts, and at those depths each factor has a lower bounded \(t\)-support. Equivalently the same cutoff proof with an extra positive margin on each large negative index justifies finite-support limits. Since \(f(kL_0)=o(k)\), the infimum of \(dk-\gamma f(kL_0)\) over \(k\ge j\) is \(dj-o(j)\). This gives the claimed estimate first for monomials and then for finite inputs, and density extends it to the same Banach stage. The extension agrees with the original operator on the curved ring by taking Laurent truncations, which converge in every curved cutoff.

## A compact procyclic action with a flat modulus

For \(\alpha\in\mathbf Z_p\) define the linear operator
\[
S^\alpha=\sum_{j\ge0}\overline{\binom{\alpha}{j}}\,T^j
\]
where the bar denotes reduction into \(\mathbf F_p\). The series converges in operator norm on every stage, uniformly in \(\alpha\). For nonnegative integers it agrees with iteration. Continuity in \(\alpha\) and density of those integers establish \(S^{\alpha+\beta}=S^\alpha S^\beta\), so \(-\alpha\) gives the inverse. The same approximation inside \(R\), using its continuous multiplication there, proves these are continuous algebra automorphisms of the curved ring. It does not define multiplication of arbitrary pairs in the individual Banach spaces.

If \(\alpha\equiv\beta\bmod p^h\), their mod-\(p\) binomial coefficients agree below index \(p^h\) (the characteristic-\(p\) identity \((1+z)^{p^h}=1+z^{p^h}\) suffices). Hence on every fixed stage
\[
\|S^\alpha-S^\beta\|\le \rho^{\,d p^h-o(p^h)}.
\]
Thus the map from the \(p\)-adic parameter to bounded operators has a modulus smaller than every fixed power of \(|\alpha-\beta|_p\). For \(b=u^d\) and \((\alpha,\beta)=(p^h,0)\) the exponent \(d p^h\) is attained on \(t\), so the leading rate cannot be improved. The image is the operator closure of the integer powers; it is a finite cyclic \(p\)-group if \(S\) has finite order, and a copy of \(\mathbf Z_p\) otherwise, since the kernel is a closed subgroup of \(\mathbf Z_p\). If useful, each stage norm can be replaced by the equivalent norm \(\sup_{\alpha\in\mathbf Z_p}\|S^\alpha x\|\), in which this action is isometric. This renorming concerns the action alone, not a Banach algebra structure.
