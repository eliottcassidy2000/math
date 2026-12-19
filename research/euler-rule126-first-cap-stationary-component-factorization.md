# A single tight-window union splits the first-cap reserve problem

The [tight-window localization](https://github.com/eliottcassidy2000/math/blob/1b9b37d5130f8b5f07dc5fe8fa4708f520992f5e/research/rule126-first-cap-tight-window-localization.md) proves that all nonempty tight Rule 126 windows at the first feasible cap $b_0$ start within three neighboring level-38 cells. Consequently the optimal stationary reserve splits into two **independent** problems, one on each side of their union. This can simplify finer endpoint computations even without finding a unique tight start.

More generally, for continuous full-support source and target CDFs $A,B$, let the union of nonempty tight $b_0$-windows be an interval $(\ell,r)$. Its length is at least $b_0$. Any feasible reserve vanishes there, by the [tight-prefix criterion](https://github.com/eliottcassidy2000/math/blob/c792e31b7d81bdf641a918e67040c7811e498e84/research/euler-rule126-first-cap-tight-prefix-reserve.md). Since the common capacity $\nu$ is nonatomic, every length-$b_0$ window sees mass on at most one of $[0,\ell]$ and $[r,1]$: seeing positive mass on both would require its length to exceed $r-\ell$. Thus the constraints on the two pieces do not interact. If $F_L,F_R$ are the optima restricted to each side with the original shifted-prefix slack, then
$$
F(b_0)=F_L+F_R.
$$
Neither side needs to know a reserve chosen on the other side. The same argument works for several disjoint tight components; each has length at least $b_0$ and separates adjacent allowed pieces.

On the left, constraints that reach beyond $\ell$ cannot all be dropped: they still cap the partial mass before hitting the forbidden segment. On the right the corresponding statement holds for windows starting inside the forbidden segment. The separation is therefore of variables, not of the baseline CDFs. It is an exact fact at $b_0$, not a near-endpoint assertion at larger caps where formerly tight windows can admit mass.

For Rule 126 the certified common intersection forbidden to all endpoint optima is itself slightly shorter than $b_0$, so a coarse numerical computation should use the **true union** for exact decomposition or deliberately discard a small additional buffer. The excess discarded stationary mass is at most the common measure of the discarded pieces. No precise value of $b_0$ or tight-start uniqueness is needed for the structural identity.
