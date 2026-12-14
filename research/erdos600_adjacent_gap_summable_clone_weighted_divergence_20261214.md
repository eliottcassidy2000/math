# Adjacent triangle-cap gaps have a divergent weighted sum

For each fixed b≥1 and η>0, write g_b(n)=F_(b+1)(n)−F_b(n). The fractional clone inequality implies
```
∑_(n≥3) [g_b(n)/F_b(n)] · [log n · (log log n)^(1+η) / n] = ∞.
```
This is an averaged statement for **each adjacent pair**, and is not pointwise divergence. The [dyadic result](https://github.com/eliottcassidy2000/math/blob/81c9dcd4f7ec26b394bf906b37d584aaee8adb1f/research/erdos600_dyadic_scale_averaged_gap_20261214.md) has the stronger unweighted logarithmic sum for b→2b.

Use the [fractional clone move](https://github.com/eliottcassidy2000/math/blob/1c2e78d696d1c06fb73622f6d9de813aa642df1f/research/erdos600_every_adjacent_cap_near_quadratic_gap_subscale_cloning_20261214.md). Put n(u)=floor(e^u), L(u)=log(n(u)²/F_b(n(u))), W(u)=log(1+g_b(n(u))/F_b(n(u))). For a step 0<s<1/10 and sufficiently large u the clone fraction from n(u) to n(u+s) is at most O(s+e^(−u)), and the comparison gives
```
W(u+s) ≥ L(u+s)−L(u)−O_b(s²+e^(−u)).
```
If the two floors agree the inequality holds trivially. Choose s_j comparable to (j+J)^(-1/2)(log(j+J))^(-(1+η)/2), with fixed sufficiently large J, and let S_j be the cumulative sums. Then ∑s_j²<∞, S_j grows like √j/(log j)^((1+η)/2), and ∑e^(−S_j)<∞. Sum the comparison over a schedule starting at any u in one fixed unit interval [U,U+1]. Integrate over that unit interval. The differences telescope **before** any averages of gaps, and their integral tends to infinity because L(u)→∞ uniformly in the tail by fixed-book triangle removal. The cumulative error is bounded.

Thus the integral of W over translates [U+S_j,U+S_j+1], counted with multiplicity, diverges. A point v lies in O(1/s_j) translates with S_j≈v−U, since the translations are increasing and nearby steps are comparable. Inverting the displayed growth of S_j gives 1/s_j=O(v(log v)^(1+η)). Therefore ∫ W(v) v(log v)^(1+η) dv diverges. On each interval [log n,log(n+1)) the function W is constant, the interval has length comparable to 1/n, and W≤g_b/F_b. This proves the sum. The borderline logarithmic power is not asserted sharp; it is what makes the quadratic clone losses summable in this schedule.
