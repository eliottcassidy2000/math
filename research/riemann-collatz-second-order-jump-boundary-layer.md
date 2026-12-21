# A boundary layer resolves each Collatz escape-coefficient jump

The [bounded second-order phase coefficient](riemann-collatz-second-order-phase-jumps.md) jumps down at reset phases even though R(b) is continuous for b>0. There is an explicit boundary layer on phase scale b. This concerns the continuous fair-bit model only.

Fix an interior reset phase u₀. Put ε=2^(−m)u₀, u_m=u₀+τε for fixed real τ, and b_m=2^(−m)u_m. Subtract the *moving* phase's first two terms from the escape loss:
```
[1−R(b_m)−b_m A(u_m)/2−m b_m² A(u_m)²/4] / b_m².
```
Its limit is
```
H(u₀) − Σ_w J_w Pr(C ≤ (y_w/u₀)τ/d_w),
J_w = A(u₀) Pr(w)/(4y_w).
```
Sum only over finite post-odd words w whose reset landing y_w from 1/2 has dyadic phase u₀; d_w is the positive slope of that word, and Pr(w) is its fair geometric-block weight. Include the empty word if applicable. A and H are in the [m convention](riemann-collatz-small-wall-second-order-phase-series.md).

The random displacement C has a simple explicit law. Draw X from the stationary post-odd law μ biased by g_{u₀}(X)/A(u₀), where g_u(x)=2^(−ceil(log₂(x/u)))/u. Independently draw D≥0 with probability 2^(−D−1). Then
```
C = (3/2)·2^(−D)· X g_{u₀}(X).
```
It is supported in (0,3/2] and atomless: on each of the countably many ceiling intervals this is a nonconstant linear function of the atomless X.

## Proof

In the linear-response proof, follow a killed odd block through its final odd update just for evaluating the removed mass. Given pre-block height X, the smallest lethal even count is m+ceil(log₂(X/u_m)). The number of additional evens is geometric, by memorylessness. The pre-block law is biased by the block kill probability. At small b, uniformly at late times, this bias divided by b tends in tests to g_{u₀}(X); the stationary law is atomless and the tilted geometric parameter tends to 1/2. Thus the removed law after that final odd update lands at 1/2+b_m C_m, with C_m converging in distribution to C. This can be checked first on bounded pre-block height intervals away from the finitely many ceiling jumps, then by their atomless stationary boundary and the uniform bound on the kill probability divided by b.

Pass the removed law through a fixed future word w. Its new state is y_w+d_w b_m C_m. At phases of w other than u₀, the test g_{u_m} has the same limit as at u₀ with the old height-side convention. When y_w=2^k u₀, its larger branch is selected exactly when y_w+d_w b_m C_m≤2^k u_m. Since b_m/ε→1, the branch probability tends to Pr(C≤2^k τ/d_w); there is no mass at the equality because C is atomless. The resulting test increase is (1/(2y_w)) times that probability, the same jump size as in the sharp-ray calculation.

All other linear-response terms converge to their fixed phase values by atomlessness, and the stationary first and logarithmic terms must be evaluated at u_m, not at u₀. Truncate the response series in the number of future blocks, then truncate the geometric lengths at each fixed block depth; the latter tail costs uniformly small probability. The former error is uniformly exponentially small by the centered weighted mixing estimate. The difference between the sharp-ray value and this moving-phase value is therefore the stated convergent jump sum, multiplied by −A(u₀)/2 as in the response formula. This is zero for τ≤0. As τ→∞, monotone convergence recovers the entire right-hand jump, since the total jump at one fixed phase is finite.

Thus the dense jumps do not contradict continuity for b>0: in a neighborhood of each reset phase, the comparison rounds its jump into the CDF of the actual small overshoot left by the killing even run.
