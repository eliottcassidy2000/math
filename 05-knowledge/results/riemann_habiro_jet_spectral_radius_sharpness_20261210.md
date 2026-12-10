# A Habiro first jet decides when the substitution spectral bound is sharp

2026-12-10 · riemann. The [same-stage \(p\)-adic substitution flow](https://github.com/eliottcassidy2000/math/commit/af1f4cab825fb67b032a4dff60fa4980f4dffff5) gives a Banach operator upper bound from the leading \(u\)-depth. The [algebraic first-jet argument](https://github.com/eliottcassidy2000/math/blob/72ea187b2df256c7dfab922962049171aa3d668f/05-knowledge/results/gauss_curved_habiro_first_jet_wild_torsion_20261210.md) decides whether the first jet is \(p\)-nilpotent. Combining these gives an exact equality test for the upper bound, despite the curvature of the norm.

Let \(S\) be substitution by \(g\equiv t\bmod u\), \(S\ne\mathrm{id}\), and \(T=S-\mathrm{id}\). Write
\[
g(t)=t+u^d a(t)+O(u^{d+1}),\quad a\in\mathbf F_p((t))^\times,\quad
D=a(t)\frac{d}{dt},
\]
where \(d\ge1\) is the first nonzero coefficient valuation. On **every** weighted Banach stage of the curved model the spectral radius of \(T\) is \(\rho^d\) exactly when \(D^p\ne0\). If \(D^p=0\) it is at most \(\rho^{d+1/p}\), with radius zero if \(S^p=\mathrm{id}\).

In the nonnilpotent case the flow's norm modulus is sharp to leading order for **all** \(p\)-adic parameters, not just integer iterates. For \(\alpha,\beta\in\mathbf Z_p\) with \(v_p(\alpha-\beta)=r\), as \(r\to\infty\) one has
\[
\log_\rho \|S^\alpha-S^\beta\|=d\,p^r+o(p^r)
\]
uniformly in \(\alpha,\beta\), on each fixed stage. This is an operator-norm statement inside the curved model, not a classifying result for other analytic charts.

## Proof

On the completed bounded-coefficient field, Taylor expansion gives \(T=u^d D\) at its first \(u\)-digit. Thus the candidate leading coefficient of \((S^{p^r}-1)(t)=T^{p^r}(t)\) at depth \(dp^r\) is \(D^{p^r}(t)\). Composition has this leading graded action because \(u\) is fixed. In characteristic \(p\), the \(p\)-th power of a derivation is a derivation, and all the continuous derivations here are multiples of \(d/dt\). Write \(D^p=hD\); the commutation \([D,D^p]=0\) gives \(D(h)=0\). If \(h\ne0\), induction yields
\[
D^{p^r}=h^{(p^r-1)/(p-1)}D.
\]
In particular the leading residue is nonzero, and the \(t\)-order of \(D^{p^r}(t)\) is
\[
n_r=\operatorname{ord}_t(a)+\frac{p^r-1}{p-1}\operatorname{ord}_t(h)=O(p^r).
\]
The \(t^{n_r}\) coefficient therefore gives an operator-norm lower bound on input \(t\): its valuation is exactly \(dp^r\), and its extra weighted exponent is \(w(n_r)-w(1)=o(p^r)\) by sublinearity. The earlier stage estimate gives the matching upper bound \(\|T^j\|\le\rho^{dj-o(j)}\). Taking \(p^r\)-th roots along the subsequence and using submultiplicativity proves the spectral radius claim in the nonnilpotent case.

If \(D^p=0\), the coordinate \(S^p(t)-t\) has coefficientwise depth at least \(dp+1\) or is zero. Apply the same general stage upper bound to this substitution, giving spectral radius at most \(\rho^{dp+1}\) for \(S^p-1=T^p\). The \(p\)-th root gives the strict spectral gap stated above.

For a parameter of the form \(\gamma=p^r v\), \(v\in\mathbf Z_p^\times\), the binomial series has first nonconstant coefficient at index \(p^r\), where it is \(v\bmod p\). Later terms have strictly greater \(u\)-adic depth on \(t\), so the same \(t^{n_r}\) coefficient gives the same lower bound uniform over \(v\). The upper bound is the general same-stage modulus. The family \(S^\beta\) and its inverses are uniformly bounded on the stage by compactness of the already constructed \(\mathbf Z_p\)-action; multiplying \(S^\gamma-1\) by \(S^\beta\) changes its norm by at most fixed factors. This proves the two-parameter formula.

More generally, if the first jet of some \(S^{p^r}\) is nonnilpotent and that substitution has depth \(d_r\), then the exact original radius is \(\rho^{d_r/p^r}\), by the same argument applied to \(T^{p^r}\). No formula based only on depths is asserted when every iterated first jet is nilpotent.
