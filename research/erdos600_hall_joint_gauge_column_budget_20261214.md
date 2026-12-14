# Optimize the Hall approximation gauge and the column budget together

The [fixed-gauge Hall proxy](https://github.com/eliottcassidy2000/math/blob/01cd5fde0bc5a693aa05f073b96fe7bc8e46bb8c/research/erdos600_hall_approximate_gain_defects_certified_decoder_20261214.md) prices physical \(\ell^1\)-operator error by distributing a mismatch between the endpoints of each unmarked exit row. The gauge need not be supplied: for a fixed marked row set and fixed rational error threshold, **one ordinary rational LP decides whether any positive gauge and any consistent proxy meet that threshold**. The best error is attained over real gauges. Certified additive-precision bounds and a rational proxy are computable in polynomial time. Selecting the marked rows themselves is a different problem.

### Decide a threshold without multiplying two variables

Write \(c_{ev}>0\) for the original physical coefficient at endpoint \(v\) of an unmarked two-parent row \(e\). Keep marked and one-parent rows unchanged. The proxy on a row to be changed has physical endpoint coefficient \(s_e/\mu_v\), with one common \(s_e>0\) and positive gauge \(\mu\). For a fixed error target \(\epsilon\ge 0\), its physical column bound is at most \(\epsilon\) exactly when the following inequalities hold for some auxiliary incidence loads \(d_{ev}\):
\[
 \sum_v\mu_v=1,\qquad \mu_v\ge\tau\ge0,\qquad
 d_{ev}\ge \pm(c_{ev}\mu_v-s_e),\qquad
 \sum_{e\ni v}d_{ev}\le\epsilon\mu_v .
\]
Maximize \(\tau\); reject infeasibility or maximum zero. The key is that the trial error \(\epsilon\) is fixed, so multiplying the physical bound by \(\mu_v\) is linear. One can allow unrestricted \(s_e\) in the LP: clamp each to the closed interval between its two positive original gauged coefficients after a positive solution is found. Clamping only reduces both absolute errors and preserves both endpoints in the proxy.

A rational bisection uses zero and a feasible upper bound \(\max_v\sum_{e\ni v}c_{ev}\) (take \(\mu\) constant and each \(s_e\) the smaller endpoint coefficient in those coordinates). The LP gives both lower certificates of infeasibility and upper proxies. Its encoding length is polynomial in the input and in the bisection precision; support stays unchanged. For the resulting rational proxy the existing finite decoder gives the same \(2\epsilon\) physical input guarantee and the same \(\epsilon\) bound on optimum leakage as before.

### Why the infimum is not a disappearing gauge

The LP test really must enforce positive gauges; a weakly feasible isolated portion of the graph cannot certify the full instance. Nevertheless the optimum is attained. Prove by induction on the number of parent sites the following statement: if positive gauges and positive proxies exist with column errors tending to at most \(\epsilon\), then there is a positive gauge and proxy at error at most \(\epsilon\).

Normalize a sequence of gauges to mass one, and clamp every \(s_e\) in its endpoint interval. By compactness pass to a simultaneous limit. Let \(A\) be the nonempty positive gauge support and \(B\) the zero support. The LP inequalities pass to the limit. If \(B\) is empty, the limit suffices. Otherwise a crossing row has \(s_e=0\) in the limit: the vanishing endpoint forces this by its column inequality. The positive endpoint \(u\in A\) is therefore charged the entire \(c_{eu}\mu_u\) for that row. On \(B\), restricting the original sequence to its internal rows cannot increase the physical column bound. By induction there is a positive solution on \(B\) at error at most \(\epsilon\).

Now scale the entire \(B\) solution (gauges and row coefficients) by a sufficiently small positive number. On each crossing row \(e=uv\), \(u\in A,v\in B\), choose \(s_e=c_{ev}\mu_v\), which leaves endpoint \(v\) unchanged and costs at most the old full charge at \(u\) as soon as \(s_e\le c_{eu}\mu_u\). Keep internal row variables on both sides. The joined gauge is positive and satisfies the bound; normalize again if desired. This shows why discarding zero coordinates without restoring their crossing loads would be wrong, and why taking a scale limit is not needed in the finished certificate.

### Exact three-site example

Use a directed triangle, with \(b=(1,4,7)\), and coefficients \(b_u+1\) at each row tail \(u\) and \(b_v\) at its head \(v\). For every gauge the sum of the signed gauged row mismatches is \(\sum_v\mu_v\); the triangle inequality shows \(\epsilon\ge1\). Set \(\mu_v=1/b_v\) and every \(s_e=1\). The physical adjustment is precisely 1 at each outgoing coefficient and zero at incoming coefficients, attaining the bound. In the constant gauge the unsigned row mismatches are \(2,2,7\), so the best bound there is at least \(11/3\). It equals \(11/3\): allocate tail/head charges \((0,2),(5/3,1/3),(10/3,11/3)\) along rows \(1\to2,2\to3,3\to1\).

This is a joint perspective normalization, not an Erdős #600 extremal claim: the physical error remains columnwise, and the common gauge can be discovered without asserting that every local coefficient can be repaired independently. Compare the [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice), where one retains the lift variables rather than optimizing projected observations separately.
