# Degree n−1 is sharp for every two-parent Hall gauge graph

The sharp cycle examples have optimal physical gauge error of algebraic degree \(n-1\) on \(n\) parents; see the [weighted cycle construction](https://github.com/eliottcassidy2000/math/blob/376b0037bff0d16779c8b50b4f0d46d682b388af/research/erdos600_hall_cycle_gauge_error_sharp_algebraic_degree_20261214.md). The same upper bound holds on **every** two-parent graph, including parallel rows and branching. The missing determinant coefficient is forced by uncrossing tight routing cuts. This settles the degree question for pairs, not for higher-valence rows.

Fix a marked set of untouched rows. The unmarked two-parent edges have positive rational endpoint coefficients; the column error allowance is \(\epsilon w_v\) for fixed positive rational \(w_v\). Singleton rows can be matched exactly. For \(n\ge2\) the optimal radius has algebraic degree at most \(n-1\) over \(\mathbb Q\). A zero radius is rational, so assume the optimal radius \(\epsilon_*>0\).

### A tight set keeps at least two coordinates glued

Use the [physical error-routing cut criterion](https://github.com/eliottcassidy2000/math/blob/48cf8f490ad8f83f00caf45cc3f644897977c38f/research/erdos600_hall_optimize_approximate_gauge_cut_criterion_20261214.md). For each edge \(e=uv\) the demand \(d_e=|c_{eu}\mu_u-c_{ev}\mu_v|\) must be divided between its two endpoints. A gauge works exactly when for every \(S\subseteq V\),
\[
 \sum_{e\subseteq S} d_e\le\epsilon\sum_{v\in S}w_v\mu_v.
\]
This follows from max-flow/min-cut on the incidence graph: a demand can be sent to either endpoint, and the worst demand subset for any set of eligible endpoints consists of all its internal edges.

Take a strictly positive optimizing gauge \(\mu_*\), which exists by [scale gluing](https://github.com/eliottcassidy2000/math/blob/b3659a3fd79686c3b4c72d1ecc5696f73410122a/research/erdos600_hall_joint_gauge_column_budget_20261214.md). At this gauge and radius, the left side minus the right side is supermodular in \(S\), since demands are nonnegative and the capacity is modular. Every value is nonpositive. Hence the tight sets are closed under intersection and union. No singleton is tight: it has no internal edge and its budget is positive. If there is a nonempty tight set, choose an inclusion-minimal one \(A\); every tight set contains \(A\) or is disjoint from it. Thus two distinct vertices of \(A\) have identical membership in all tight sets. The vectors \(w\mathbf1_S\) for the tight sets have rank at most \(n-1\): divide those two coordinates by their positive weights and they agree. If there are no nonempty tight sets the same rank bound is immediate.

### The determinant still has to vanish, but loses its top degree

Fix any closed sign chamber for the edge mismatches containing \(\mu_*\), choosing either sign for a zero edge. Its defining inequalities are homogeneous linear in \(\mu\) with constant rational coefficients. Within it every cut inequality has row vector \(a_S-\epsilon w\mathbf1_S\), with \(a_S\) rational and independent of \(\epsilon\). Let \(M(\epsilon)\) be the matrix of all active inequalities (tight sign constraints and tight cut constraints) at \((\mu_*,\epsilon_*)\), treating their rows as polynomials in the trial parameter. Put \(r=\operatorname{rank} M(\epsilon_*)\le n-1\), since \(\mu_*\ne0\) is in its kernel.

There is a nonzero polynomial among the \((r+1)\)-minors of \(M(\epsilon)\). Otherwise the rank is identically at most \(r\), and a nonzero \(r\)-minor at the optimum keeps the rank \(r\) locally. Solving those \(r\) independent equations for the pivot coordinates while fixing the other coordinates at their values in \(\mu_*\) supplies a continuous local kernel vector through \(\mu_*\) (for rank zero keep \(\mu\) constant). It remains positive. The finitely many inactive inequalities remain strict, and every active inequality is still an equality. This would give a feasible positive gauge at a slightly smaller radius, a contradiction.

The nonzero minor vanishes at \(\epsilon_*\). If \(r<n-1\), its degree is at most \(r+1\le n-1\). If \(r=n-1\), the potential degree-\(n\) coefficient is the determinant of the parameter-coefficient rows: these are zero on sign constraints and \(-w\mathbf1_S\) on tight cuts. Their rank is at most \(n-1\) by the minimal-tight-set argument, so that coefficient vanishes too. This proves the bound without solving the exponential cut family or assuming a generic LP basis.

For unit budgets the cited cycle family attains degree \(n-1\) for every \(n\ge3\), hence branching and parallel rows cannot increase the worst-case degree in this model. The proof does not require a bound on the number of exits. It does require that each mismatch is one nonnegative demand on a pair; a higher-valence row generally does not reduce to splitting one demand in this way. This is the degree of the approximation radius, not the fixed-matrix leakage or the Erdős #600 extremal gap.
