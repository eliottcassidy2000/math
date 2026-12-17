# Variance-controlled signed clocks quantify recovery for every irrational far rectangle

The [cubic inverse for badly approximable delays](https://github.com/eliottcassidy2000/math/blob/a7b3056103b6ed0fc995923dc141e7883ddfea75/research/hardy-littlewood-badly-approximable-far-rectangle-sharp-cubic-inverse.md) compares two distributions of signed histories. Its worst-case per-step likelihood estimate needs a step budget comparable to the inverse-square of the count error. A conditional-variance calculation removes that limitation and gives an inverse in terms of the **actual odd near-return spectrum**, even for irrational ratios with very long near-return times.

Use the same normalization, τ=−log β, σ=−log α, u(t)=log of the scale-normalized count, and ε the late limsup of absolute relative rectangle error. Assume the count is nonnegative, nondecreasing and has the same eventual upper bound as in the previous proof. For small ε and irrational σ/τ, write M=limsup|u(t)|. Then
```
M ≪ inf_(a,b>0 integer, b odd) ( |aτ−bσ| + ε(a+b)^2 ).
```
As one consequence, if ||qσ/τ|| ≥ c q^(−κ) for all q≥1, with κ≥1, then
```
M ≪ ε^(1/(2κ+1)).
```
At κ=1 this recovers the sharp cubic inverse. No sharpness is claimed for κ>1. Neither bound estimates the four-prime rectangle for actual primes.

## The change of probabilities is paid for by conditional variance

Write the normalized log equation
```
u(v)=w(v)u(v−τ)−(1−w(v))u(v−σ)+e(v).
```
Here |e|≪ε+o(1) on the late tail. After removing log(1+r) from the log-sum-exp, w is its integrated derivative along the segment from zero to the inputs u(v−τ) and −u(v−σ). Thus its deviation from the constant τ probability β has the stronger pointwise bound
```
|w(v)−β| ≤ C |u(v−τ)+u(v−σ)|.
```
Let P be the true path measure, with τ step at v chosen with probability w(v), and let Q be the independent path measure with probability β. From an extremal sequence of starting points, define Y_j to be u at the endpoint of the j-th step, multiplied by its parity sign and by the initial extremal sign. Its conditional drift is bounded by Cε+o(1), since the expansion uses the exact signed equation. At the next step its conditional variance is
```
w(v)(1−w(v)) [u(v−τ)+u(v−σ)]².
```
For late windows, w(v) is bounded away from 0 and 1. For any fixed horizon N, summing the conditional variance identity for Y_j gives
```
E_P sum_(j<N) Var(Y_(j+1) | past) ≤ C(M² + N M ε)+o(1).
```
Indeed E[Y_(j+1)² | past]−Y_j² equals that variance plus 2Y_j times its conditional drift plus the drift squared, and all |Y_j| are at most M+o(1). The one-step relative entropy of Bernoulli(w) from Bernoulli(β) is at most C(w−β)² on the compact probability interval (Taylor expansion). The entropy chain rule now gives KL(P||Q)≤C(M²+NMε)+o(1). In particular, if Nε=O(M), the two path measures differ in total variation by O(M)+o(1), by Pinsker's inequality. This comparison no longer loses a factor exp(C N M²).

## Convert each signed near return into a bound

Choose any positive integers a,b with b odd, put Δ=|aτ−bσ|, and take N a sufficiently large fixed multiple of (a+b)², N′=N+a−b. Choose the extremal subsequence with E_P Y_0 tending to M, and use the same origin for both depths. The earlier [binomial overlap argument](https://github.com/eliottcassidy2000/math/blob/a7b3056103b6ed0fc995923dc141e7883ddfea75/research/hardy-littlewood-badly-approximable-far-rectangle-sharp-cubic-inverse.md) applies to the constant-probability laws: compare k σ steps at depth N with k−b at depth N′, for the one parity of k making the earlier endpoint positive. There is a fixed positive common mass in the central binomial ranges, because |a|+|b|=O(sqrt(N)) and the parity restriction keeps order sqrt(N) choices. If M>2Δ, on every paired endpoint at least one signed value is below 3M/4: otherwise the count would drop by at least 3M/2 across distance Δ, contrary to u(t+h)−u(t)≥−h. Hence the two baseline bad-event probabilities sum to a fixed positive constant or more.

If Nε≥c₀M for a small fixed c₀, this already bounds M by a constant times (a+b)² ε. Otherwise the entropy comparison applies and transfers a positive fraction of the baseline bad probability to a true walk (M is small by qualitative recovery plus the fixed-path quantitative argument). Yet its expected deficit from M is O(Nε)+o(1), so the bad probability is O(Nε/M)+o(1). Taking c₀ sufficiently small gives a contradiction. This proves the bound for each near return, then for the infimum. All horizons are fixed during each late-scale limit, although the chosen horizon may grow as ε shrinks.

For the finite-type consequence, approximate 2σ/τ by Dirichlet at denominator at most Q. The denominator after reduction is ≫Q^(1/κ) by the stated lower bound, so the first denominator-many rotation samples cover a mesh of order Q^(−1/κ). An odd near return with a+b=O(Q) and Δ=O(Q^(−1/κ)) follows by offsetting the samples by σ/τ. Minimize Q^(−1/κ)+εQ² to obtain the claimed power.

The new mechanism is variance charging, not a new Diophantine approximation estimate. Near an extremal history, the two signed children cannot keep disagreeing at full amplitude: their squared difference is precisely the amount of information spent in changing the path law, and the second moment pays for it only once.
