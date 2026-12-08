# The marked triangle over number fields: ideal classes and ramification

This extends the [rational triangle](README.md) without assuming a principal common-content ideal or a common archimedean ordering. It yields an exact accounting identity, **not** the uniform abc inequality announced by Alpöge.

Let \(K\) be a number field, \(d=[K:\mathbb Q]\), and \(a+b=c\) with three nonzero entries in \(K\). Choose integral representatives by common scaling. Put \(J=(a,b,c)\), \(m_\mathfrak p=v_\mathfrak p(J)\), and \(j_{x,\mathfrak p}=v_\mathfrak p(x)-m_\mathfrak p\). By the sum relation, at least two entries attain the minimum at each prime. Write \(\mathfrak r_x\) for the product over primes where \(j_{x,\mathfrak p}>0\) and \(\mathfrak r=\mathfrak r_a\mathfrak r_b\mathfrak r_c\); those three supports are disjoint. Equivalently \(\mathfrak r\) is the support of primes where \(x=a/c\) or \(1-x=b/c\) is not a unit, which is the radical read by the announced fixed-degree files. Set \(I_x=(x)\mathfrak r_x^{-1}\). An admissible reading is \(A+B=C\) with \(A\in I_a,B\in I_b,C\in I_c\).

**Exact sequence.**
\[
0\longrightarrow\mathcal O_K
  \ \xrightarrow{u\mapsto(ua,ub,uc)}\
 \{(A,B,C)\in I_a\oplus I_b\oplus I_c:A+B=C\}
  \ \xrightarrow{\,aB-bA\,}\ (abc)J^{-1}\mathfrak r^{-1}
  \longrightarrow0.
\]
Check at each localization: divide the entries and admissible readings by a local generator of \(J\), leaving at least two unit entries. At a prime where all three are units one can realize an arbitrary integral determinant. Where the only positive residual valuation is \(j\) on, say, \(a\), \(aB-bA\) must lie in the \((j-1)\)-st ideal power, and taking \(B=0\), varying \(A\), realizes that ideal because \(b\) is a unit and the third congruence is absent. Relabel when necessary, then restore two powers of the common local scaling. The target thus has valuation \(\sum_x v_\mathfrak p(x)-m_\mathfrak p-\mathbf1_{\mathfrak p\mid\mathfrak r}\). A submodule equality holds when all localizations agree. In the kernel all normalized slopes coincide, and one unit entry in every local chart forces that common value into \(\mathcal O_K\).

Write \(\mathfrak I=(abc)J^{-1}\mathfrak r^{-1}\). A nonzero determinant \(W\in\mathfrak I\) has a positive ideal-index cost \(N\mathfrak K\), where \(\mathfrak K=(W)\mathfrak I^{-1}\) is integral. The possible costs are **exactly** the norms of integral ideals in the class \([\mathfrak I]^{-1}\): if \(\mathfrak I\mathfrak K\) is principal, its generator is an allowed \(W\). At each complex or real embedding the three normalized slopes have diameter
\[
 \operatorname{diam}_\sigma(W)=
 \frac{|\sigma(W)|\max(|\sigma(a)|,|\sigma(b)|,|\sigma(c)|)}
      {|\sigma(abc)|}.
\]
Multiply over all embeddings, counting conjugate ones separately, then divide logs by \(d\). With \(h=\log H(a:b:c)\) the usual absolute log projective height and \(r=d^{-1}\log N\mathfrak r\), this gives
\[
 \inf_{W\neq0}\frac1d\sum_\sigma\log\operatorname{diam}_\sigma(W)
 = h-r+\frac1d\log\min_{[\mathfrak K]=[\mathfrak I]^{-1}}N\mathfrak K.
\]
The height of \(a/c\) differs from \(h\) by at most \(\log2\) because \(b=c-a\) and the nonarchimedean maxima agree. The extra term vanishes exactly in the principal case. Minkowski bounds it by \((\log|\Delta_K|)/(2d)+\log(4/\pi)\), using the elementary form \(N\mathfrak K\le(4/\pi)^{r_2}(d!/d^d)\sqrt{|\Delta_K|}\). One cannot silently set this term to zero uniformly over number fields. Division by a chosen reference at each place makes the local charts easy, but does not remove the ideal-class charge for finding a *global* integral reader.

## Exact change-of-field cost

For a finite extension \(L/K\), use the same three entries. At \(\mathfrak P\mid\mathfrak p\), let \(e=e(\mathfrak P/\mathfrak p)\), \(f=f(\mathfrak P/\mathfrak p)\). All valuations of the old entries and \(J\) scale by \(e\), but the reduction by one for the radical still occurs only once. Therefore
\[
 \mathfrak I_L=(\mathfrak I_K\mathcal O_L)
      \prod_{\mathfrak p\mid\mathfrak r,\ \mathfrak P\mid\mathfrak p}
            \mathfrak P^{e-1}.
\]
The additional ideal divides the relative different (locally the exponent of the different is at least \(e-1\)). Equivalently
\[
 r_K-r_L=
 \frac1{[L:\mathbb Q]}\sum_{\mathfrak p\mid\mathfrak r}
                   \sum_{\mathfrak P\mid\mathfrak p}
                 f(e-1)\log N\mathfrak p .
\]
At a bad prime of \(K\) with at least one ramified extension place, a determinant in \(K\) satisfying the extended constraints must gain a full extra base-prime factor: round \(e\,v_\mathfrak p(W)\ge e\,v_\mathfrak p(\mathfrak I_K)+e-1\) to the next integer. At an unramified or good prime no new factor is required. This is a clean literal transport law induced by the cost of one lost digit. It also splits two independent effects: ramification tightens the local target, while an extension may make a nonprincipal class principal and remove the index charge.

For instance \(1+8=9\) has primitive \(W=12\) over \(\mathbb Q\). In \(\mathbb Q(\sqrt2)\), only 2 among the bad primes ramifies. The target ideal becomes \((12\sqrt2)\), whereas the determinant restricted to \(\mathbb Q\) must be a multiple of 24. The model distinguishes a new local reader from an old reader extended into the new context.

## Remaining proof obligation

The fixed-field model turns abc into bounding the scale of a nonzero shared determinant relative to the radical. Neither the exact sequence nor the local divisor formula supplies a nontrivial upper bound on the archimedean size. The change-of-field formula identifies a real discriminant term, but does not derive the quantified relative or uniform inequalities in the attached Lean statements. A promising but still conjectural next step is an auxiliary-section construction that obeys the same local divisibility, survives all shared-reference changes, and gives a nonzero reading with an archimedean bound that does not already assume abc. The polynomial derivative shows what such a gain would look like; the Fermat examples exclude the naive fixed-integral-weight imitation.
