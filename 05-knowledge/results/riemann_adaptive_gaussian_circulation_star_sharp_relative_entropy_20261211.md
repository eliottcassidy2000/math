# A star maximizes the leading adaptive Gaussian-circulation entropy

The [adaptive detection threshold](https://github.com/eliottcassidy2000/math/blob/2c9f90d52697da1f3c6462e908303aa0fa36cb7a/05-knowledge/results/gaussian_circulation_adaptive_arrow_query_linear_threshold_20261211.md) gives O(m/n) total variation for m raw-current queries. Here a predictable charge assignment gives a sharp constant for a different, stronger-to-compute metric: in the direction independent currents versus circulation, the **largest relative entropy, even with adaptive raw queries, is attained to leading order by a fixed star**.

Precisely, uniformly for m→∞ with m≤bn, fixed b<1,

    sup_policy KL(P₀ || P₁)
      = (1/2) Σ_(t=0)^(m−1) t/(n−t)² + o_b(m²/n²).

At m/n→u∈(0,1), the answer tends to (1/2)[u/(1−u)+log(1−u)]. At m=o(n) the sharp leading constant is m²/(4n²), four times smaller than the earlier general upper coefficient. This does not show that a star maximizes total variation or a different testing metric at linear budgets.

## Partition each innovation before seeing it

Write d_i(t) for current queried degrees, D_i(t) for null current divergences, and Y for the next independent standard Gaussian innovation. Assign Y (with incidence sign) to the higher-degree endpoint, breaking ties predictably. Call the resulting divergences H at the receiving endpoints, and U for the other endpoints, so D=H+U. Under the null

    E Σ_i H_i(t)² = t,

because each read adds an innovation to exactly one H coordinate.

In contrast, **each vertex receives only O(√m) unassigned innovations**. Before its queried degree reaches K=ceil(√m), it can receive at most K. After that, any unassigned edge at this vertex must go to a different neighbor with pre-query degree at least K. Such neighbors have final degree at least K, so there are at most 2m/K. This bound is pathwise; the decisions can depend on the entire transcript.

Number vertices in discovery order, giving one or two new numbers before the new value is revealed. For any fixed discovered-vertex number, its successive signed innovations, and likewise its subsequence of unassigned innovations, are standard normals along their exposure clock: stopping or choosing the sign is predictable before the draw. One can pad the clock on paths where no more such edges arrive. Union bounds over the at most 2m ranks and their at most m exposures give

    E max_(i,t:d_i(t)>0) |D_i(t)|²/d_i(t) = O(log(m+1)),
    E max_(i,t) |U_i(t)|² = O(√m log(m+1)).

These bounds do not condition on the final degree, which could bias the selected histories.

## Diagonalize the resolvent only to the needed accuracy

Write L_t=diag(d(t))−A_t for the queried graph Laplacian. A_t has Frobenius norm √(2t), so the resolvent identity and the lower spectral bound n−t−1 show

    || (nI−L_t)^(-1) − diag(1/(n−d_i(t))) || = O_b(√t/n²).

The next mean under circulation is −b_e^T(nI−L_t)^(-1)D(t). Since E||D(t)||²=2t exactly, replacing the resolvent by its diagonal has cumulative expected squared error O_b(m³/n⁴). Its cross term with the leading approximation is o_b(m²/n²).

For the diagonal mean on edge ij, the two square terms are bounded at leading order by the H terms: the cumulative contribution of the discarded U squares is O_b(m^(3/2)log(m+1)/n²), and Cauchy–Schwarz makes the H,U cross terms o_b(m²/n²). The H charge gives the sharp bound

    E [H_i(t)²/(n−d_i(t))² + H_j(t)²/(n−d_j(t))²]
       ≤ t/(n−t)²,

even when the choice of i,j chases their imbalances.

The cross term between endpoints of the diagonal mean is also lower order. With final degrees d_i and M=max |D_i(t)|/√d_i(t), its sum in absolute value is at most O_b(M²/n²) times Σ_(ij queried)√(d_i d_j). No edge is repeated, so Cauchy–Schwarz and Σ_i d_i=2m give

    Σ_(ij queried)√(d_i d_j)
      ≤ √[m Σ_(ij queried)d_i d_j]
      ≤ √2 m^(3/2).

The expected cross term is O_b(m^(3/2)log(m+1)/n²). Altogether the sum of the expected squared conditional means is at most Σ t/(n−t)² plus o_b(m²/n²).

## Entropy and attainment

The earlier conditional variance satisfies v_e=1−O_b(t/n²) uniformly. In the Gaussian KL chain rule its pure variance cost is O_b(t²/n⁴), and the denominator v_e in the mean term changes the total only by relative o(1). This proves the adaptive upper bound.

For a fixed star, the observed circulation covariance has one eigenvalue (n−m−1)/(n−2) and m−1 eigenvalues (n−1)/(n−2), whereas under the null it is the identity. The direct Gaussian KL formula gives the matching upper expression to leading order, both at m/n→u>0 and at m/n→0 with m→∞. The limiting integral is half the integral of s/(1−s)² from 0 to u. All claims are for raw Gaussian transcripts and simple, nonrepeated queries; sign-only policies inherit the upper bound by data processing but need not attain it.
