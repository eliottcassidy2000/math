# Tight congestion sets remove one degree, unless row shapes change the routing weights

The [Hall threshold LP](https://github.com/eliottcassidy2000/math/blob/e5c183ae26862af1509676d3fb8651c21abf88c7/research/erdos600_hall_gauge_error_algebraic_degree_20261214.md) gives a degree-\(N\) upper bound with \(N\) physical parents. **For two-parent rows of common gauged shape the exact upper bound is \(N-1\)**, for \(N\ge2\). This allows arbitrary positive rational input coefficients, positive rational physical source weights, parallel rows, and any fixed set of excluded marks. The [cycle family](https://github.com/eliottcassidy2000/math/blob/376b0037bff0d16779c8b50b4f0d46d682b388af/research/erdos600_hall_cycle_gauge_error_sharp_algebraic_degree_20261214.md) attains the bound for every \(N\ge3\). In contrast, *prescribed row-dependent shapes* can attain the full degree \(N\) already at \(N=2\).

## Common shape: tight cut uncrossing

Write \(d_v>0\) for the fixed physical source weights and \(\mu_v>0\) for the gauge. For an unmarked edge \(e=uv\) let \(w_e(\mu)=|c_{eu}\mu_u-c_{ev}\mu_v|\). The [edge-to-parent flow test](https://github.com/eliottcassidy2000/math/blob/48cf8f490ad8f83f00caf45cc3f644897977c38f/research/erdos600_hall_optimize_approximate_gauge_cut_criterion_20261214.md) requires, for every vertex set \(S\),
\[
 F_\mu(S):=\sum_{e\subseteq S}w_e(\mu) \;\le\; t\sum_{v\in S}d_v\mu_v.
\]
It applies with these weights because each edge mismatch can be split in any proportion between its two endpoints, and the capacities are \(t d_v\mu_v\). The function \(F_\mu\) is supermodular: the internal-edge indicator of each row is supermodular and its weight is nonnegative. The right side is modular. Thus at a feasible \((\mu,t)\), the tight sets form a lattice closed under unions and intersections. In particular, if \(t>0\), no singleton is tight. If \(A\) is an inclusion-minimal nonempty tight set, every tight set either contains all of \(A\) or misses it. Therefore any two vertices of \(A\) have proportional columns in the parameter dependence of the tight cut rows (their fixed \(d_v\) factors may differ). The parameter matrix on those rows has rank at most \(N-1\).

To translate this local rank fact into a global degree bound, let \(t_*>0\) be the attained minimum. Use the [attainment argument](https://github.com/eliottcassidy2000/math/blob/61a83241eca360ee413bc07ad100101a57d0ba1e/research/erdos600_hall_optimize_approximate_gauge_by_lp_20261214.md); positive source weights simply divide each column error by a positive constant, and the proof never increases a column error. Normalize \(\sum_v d_v\mu_v=1\) and choose a rational lower bound \(l>0\) smaller than every gauge coordinate of one optimum. Work in one closed mismatch-sign chamber containing that optimum and impose \(\mu_v\ge l\). Each cut is then a linear inequality at fixed \(t\). The feasible polytope is nonempty and compact at \(t_*\), so choose a vertex with a nonsingular \(N\)-row active basis, counting the normalization equation.

Continue that basis solution rationally in \(t\) near \(t_*\), using its nonvanishing basis determinant. All constraints strict at the vertex stay strict in a neighborhood. Below \(t_*\) feasibility fails, so along a sequence approaching \(t_*\) from below at least one fixed previously tight constraint fails. It cannot be in the basis. Append that constraint to the basis and append the right-hand-side column to form a square bordered matrix. Its determinant vanishes at \(t_*\) but is not identically zero, since it measures that row's nonzero slack times the basis determinant on the failing sequence.

Every cut row in this determinant was tight at the **same** vertex and at the **same** parameter. All other rows, including the border column of right-hand sides, have constant coefficients in \(t\). Hence the linear parameter coefficient matrix has rank at most \(N-1\) by the lattice argument (rank zero if there are no nonempty tight cut rows). A determinant \(\det(B+tC)\) has degree at most \(\operatorname{rank}C\), by multilinearity in its columns. The nonzero rational polynomial just constructed therefore proves the claimed bound. At \(t_*=0\) the result is immediate. This argument counts degree, not the number of candidate cuts or bases.

## Weighted shape: a two-parent quadratic

Following the [prescribed shape convention](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md), replace row \(e\) by coefficients \(q_{ev}s_e/\mu_v\), where \(q_{ev}>0\) is prescribed. Use two parallel rows and two parents \(u,v\), with both original rows \((1,1)\) and prescribed shapes \((1,1)\) and \((K,1)\), for a rational \(K>1\) that is not a square. Both physical source weights are one. Normalize the gauge to \((r,1)\).

In row-scaled units the two discrepancies are \(D_1=|r-1|\) and \(D_2=|r/K-1|\). For every proxy, multiplying the physical column errors by \(r\) and 1 respectively bounds the two resulting loads by \(rt\) and \(t\). Giving those loads prices \((1,K)\), the triangle inequality on each row yields
\[
 t(r+K)\ge D_1+K D_2\ge K-1.
\]
Giving them prices \((1,1)\) instead yields
\[
 t(r+1)\ge D_1+D_2\ge r(1-1/K).
\]
For \(r\le\sqrt K\) apply the first bound, and for \(r\ge\sqrt K\) apply the second (the function \(r/(r+1)\) increases). Both bounds at \(r=\sqrt K\) equal \(1-1/\sqrt K\). This value is attained: use \(s_1=1\) and \(s_2=r/K\), giving proxy rows \((1/r,1)\) and \((1,r/K)\) and column errors exactly \(1-1/\sqrt K\). Thus for \(K=2\), two parents give degree two. The all-one-shape cut saturation lattice cannot be reused here: dropping an amount of a defect at one endpoint and moving it to the other now exchanges different physical amounts, with a conversion rate depending on the row.

This separates unweighted routing from weighted shapes, not exact fixed-matrix leakage from its approximation. Neither result resolves the [Erdős #600 extremal gap](https://conjectures.io/problems/erdos600-erdos-600-parts-i).
