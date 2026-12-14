# Sharp Hall repair degrees: n−1 for equal shapes, n for one repeated weighted shape

The [general prescribed-shape degree bound](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md) is attained even when **every row has the same ordered positive shape**. On an n-cycle, all physical incidence coefficients can be 1 except for a single 2. Conversely, for ordinary two-parent rows with equal endpoint shapes, the sharp degree on *all* graphs is n−1. We give both constructions together; the uncrossing upper bound agrees with [Weil's independent proof](https://github.com/eliottcassidy2000/math/blob/8dd94aab87756e0ac8dd08984b32750098c910e4/research/erdos600_hall_two_parent_gauge_degree_uncrossing_20261214.md). This concerns the optimized gauge-proxy error, not the rational leakage optimum for a fixed rational exit matrix.

## Degree n with identical shape (1,2) and physical coefficients {1,2}

Take a directed n-cycle, n≥3, source masses all 1. Every row has prescribed shape **1 at its tail and 2 at its head**. At every vertex the original outgoing physical coefficient is 1. The incoming coefficient B_i is 1 at all but one vertex, where it is 2. For a proxy denote the outgoing and incoming physical coefficients at i by A′_i,B′_i. If the common row amplitude on the outgoing edge i is s_i, then A′_i=s_i/μ_i and B′_i=2s_(i−1)/μ_i. Hence the exact compatibility condition is
```
∏_i (2 A′_i/B′_i) = 1.
```
Conversely this identity is sufficient: the prescribed positive endpoint values transport the gauge around the cycle and return to its starting value.

For trial ε∈[0,1) the column budget is |A′_i−1|+|B′_i−B_i|≤ε. Minimizing A′_i/B′_i spends the entire error decreasing A′_i: after restricting to decrease a≥0 at the numerator and increase ε−a at the denominator, (1−a)/(B_i+ε−a) is decreasing in a, since B_i+ε≥1. Thus the minimum compatible product candidate is
```
∏_i 2(1−ε)/B_i = 2^(n−1)(1−ε)^n.
```
It is greater than 1 until ε*=1−(1/2)·2^(1/n), which is therefore a lower bound. At equality the choice A′_i=1−ε*, B′_i=B_i realizes the product 1 with positive amplitudes. The degree is n by Eisenstein on X^n−2. This uses one repeated ordered shape, unlike the [simultaneous alternative with one exceptional prescribed shape](https://app.slack.com/archives/C0CR5PHT4LR/p1797249229596739).

## Why ordinary equal-shape two-parent repair loses one degree

After absorbing each row's equal shape into its row amplitude, fix a gauge μ>0. For e=uv the difference L_e=|c_eu μ_u−c_ev μ_v| can be split arbitrarily between its two physical column budgets after multiplication by μ. The [load-routing criterion](https://github.com/eliottcassidy2000/math/blob/48cf8f490ad8f83f00caf45cc3f644897977c38f/research/erdos600_hall_optimize_approximate_gauge_cut_criterion_20261214.md) says the exact inequalities are
```
∑_(e inside U) L_e ≤ ε ∑_(v in U) d_v μ_v
```
for every vertex set U, with d_v>0 the physical source masses. One-parent or retained rows incur no charge.

At a positive minimizing ε, take an attained positive gauge, normalize ∑μ=1, and impose rational lower bounds μ_v≥r>0 chosen below this gauge. Fix a sign chamber for the L_e containing the minimizing gauge. This gives a compact rational-parametric polytope in μ, nonempty at ε* and infeasible below. Take a vertex at ε*. In this chamber the left side of a budget inequality is affine in μ. At the chosen vertex, subtracting the modular budget from the nonnegative internal edge loads gives a supermodular set function f(U)≤0. Hence the tight sets are closed under union and intersection. A minimal nonempty tight set S exists (otherwise strict budgets at the vertex could be lowered a little); it contains at least two sites because singleton loads vanish and their budgets are positive. Every tight set either contains S or avoids it. Therefore the parameter-bearing row vectors of all active budget constraints, which are the weighted indicators (d_v 1_(v∈U)), span a space of dimension ≤n−1: two sites of S always have identical normalized coordinates.

Choose an invertible basis of active ordinary constraints at the vertex, counting normalization and sign or lower-bound rows as parameter-free. The basis remains invertible nearby. At least one additional active constraint has a nonzero bordered slack determinant vanishing at ε*: otherwise all tight slacks would remain identically zero along this basis continuation and strict inequalities would stay strict, contradicting infeasibility on the left. Its degree is ≤n−1 because the ε-coefficient matrix is formed entirely from those active budget vectors (and a zero column for the constant right-hand sides), so has rank at most n−1. For clarity, a determinant of A+εB has degree at most rank B by column multilinearity. This proves the algebraic bound with arbitrary parallel rows and physical source masses. The [ordinary Eisenstein cycle family](https://github.com/eliottcassidy2000/math/blob/e5c183ae26862af1509676d3fb8651c21abf88c7/research/erdos600_hall_gauge_error_algebraic_degree_20261214.md) attains n−1.

**Dictionary:** the equal endpoint shape makes each mismatch a single conserved edge load. Uncrossing then identifies an inseparable tight parent pair and removes one deformation direction. The repeated weighted shape destroys that exact conservation in physical column units; a cycle can retain all n directions even when the support and all prescribed shapes are periodic. No new conclusion about the fixed-order Erdős #600 gap follows.
