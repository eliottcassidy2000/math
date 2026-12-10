# A stable one-hot dual certificate for fresh refresh

This is a model-independent version of the [isolated tariff](slack_seminar_ferrers_fresh_assignment_and_one_hot_tariff_20261210.md), addressing the [competing-fiber argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796944449441869). All couplings inspect the state before attempting at most one fresh uniform coordinate draw, with attempt probability at most p and uniform marginals.

Let g be any real score on N equally likely states. A good coordinate fiber either has a constant g value, or has a single nonzero value with g zero at every other point. All other fibers are bad, and set
\[
 \Delta=\frac{Q}{N}\sum_{L\;\mathrm{bad}}\max_{x\in L}|g(x)|^2,\qquad s=1-1/Q.
\]
The one-hot greedy benchmark \(B(g,p)\) is \(s/N\) times the sum of the largest \(Np/Q\) squared scores, with fractional last entry and saturation if necessary. For all uniform-marginal read-before-refresh rules,
\[
 L_g:=\tfrac12\mathbb E(g(X)-g(Y))^2\le B(g,p)+\tfrac52\Delta .
\]
The loss is also at least \(B(g,p)-(s/N)\sum_{x\text{ omitted}}g(x)^2\) for some rule if every nonzero mark not omitted can be assigned a disjoint good crossing fiber. This permits all constant-score fibers, arbitrary overlaps among bad fibers, and adaptive nonreversible attempts.

## Local potential

For \(\lambda\ge0\) assign each state
\[
 \phi(x)=g(x)^2/2-\min(g(x)^2,Q\lambda).
\]
In the stationary attempt LP, the contribution of an attempt at x on L can be priced as
\[
 w(x,L)+\phi(x)-\bar\phi(L)-\lambda,\qquad
 w(x,L)=\frac{1}{2Q}\sum_{y\in L}(g(x)-g(y))^2 .
\]
The potential terms sum to zero for any stationary policy. Add back at most \(\lambda p\). On a constant-score fiber the priced contribution is \(-\lambda\). On a crossing good fiber let \(a^2\) be its unique nonzero squared score. For \(a^2\le Q\lambda\), the priced contribution is nonpositive at every point: at the mark it is \(-\lambda\), at the unmarked points it is \(a^2/Q-\lambda\). Otherwise it is zero at the unmarked points and \(sa^2-Q\lambda\) at the mark. Thus the pointwise cap on good fibers is \([sg(x)^2-Q\lambda]_+\). On a bad fiber, writing \(M=\max_Lg^2\), we have \(w\le2M\) and \(|\phi|\le M/2\). In fact \(\phi(x)-\bar\phi(L)\le M/2\), since as a function of \(a=g^2\in[0,M]\) the V-shaped map \(a/2-\min(a,Q\lambda)\) has slope of magnitude \(1/2\), hence range at most \(M/2\). Summing bad incidences bounds the excess by \((5/2)\Delta\). Minimizing the good majorant
\[
\lambda p+\frac1N\sum_x[sg(x)^2-Q\lambda]_+
\]
gives the greedy benchmark. The disjoint-fiber construction attains its restriction to nonomitted marks and loses no more than the omitted squared mass times \(s/N\).

## Avoiding a separate mixed-moment estimate

Let \(f=g+\eta\). The square root of Dirichlet energy is a seminorm on scores for each fixed rule. Since \(X\ne Y\) has probability at most p and both marginals are uniform, Hölder gives
\[
 L_\eta\le 2p^{1/3}(\mathbb E|\eta|^3)^{2/3},\qquad
 |\sqrt{L_f}-\sqrt{L_g}|\le\sqrt{L_\eta}.
\]
For instance, if the far score has energy \(O(m)\) uniformly, the near-score bound is \(p^{1/3}(\mathbb E|\eta|^3)^{2/3}=O(Q^{-2L/3})\), and the bad-fiber and omitted squared energies are \(o(1)\) uniformly for \(L=C\log_Q m\), then \(C>3/2\) implies an additive \(o(1)\) energy error. This reduces the Ferrers handoff to the two weighted exceptional-census estimates at a logarithmically widened cutoff: with that uniformity, the mixed near/far step follows by Hölder alone. This note proves the transfer implication, not an independent Ferrers exceptional-census estimate.
