# Complete classification of vanishing depth bias for nested deadline menus

For longest-gap insertion with depth-j split fractions 1/2±d_j, assume 0≤d_j<1/2 and d_j→0. Then the cubic competitive ratio converges to its sharp universal optimum **if and only if Σ d_j²=∞**. In the divergent case the threshold overshoot tends to Uniform[0,log 2], even for sparse or nonmonotone depth biases. Hence every power limit from the [real-power optimum](https://github.com/eliottcassidy2000/math/blob/c2ebe4667708fe7c8728174a3cf07cd1bdfbe2b5/research/gilbreath-nested-deadlines-real-powers-and-phase-rigidity.md) is attained by the same schedule. In particular d_j=c j^(−a) works for every 0<a≤1/2 when the split fractions are valid. No lower restriction on a is required.

This extends the [mean-centered window argument](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-gilbreath-nested-deadline-split-decay-phase-diagram.md) and the [critical logarithmic bias](https://github.com/eliottcassidy2000/math/blob/42cb4b1d535bdad7fd38cff627c5be0b4432faee/research/gilbreath-nested-deadlines-critical-logarithmic-perturbation.md). The difference is that the total increment variation over the crossing window does not need to vanish. Instead, count all possible crossing depths using a normal approximation accurate enough for fixed-width intervals.

## Fixed-width local estimate from shrinking increments

Let h=log 2. On the size-biased path, X_j independently takes −log(1/2±d_j) with probabilities 1/2±d_j. Let S_n=Σ X_j, mean μ_n, and variance σ_n². The means per step tend to h. The variances per step are asymptotic to 4d_j² at nonzero d_j, so σ_n→∞ in the divergent case. Also σ_n=O(sqrt(n)), because all decrements are bounded (only finitely many d_j can stay away from zero).

Write Y_j=X_j−E X_j. Since sup |Y_j|→0, for every ε>0 the tail sum of E|Y_j|³ is at most ε times the tail sum of Var(Y_j). The finite initial part divided by σ_n² vanishes. Consequently

    Σ_(j≤n) E|Y_j|³ = o(σ_n²).

Apply the [non-iid Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf) after variance normalization: its distribution-function error is o(1/σ_n), not just o(1). Therefore for any fixed u>0, uniformly in t,

    Pr(t ≤ S_n ≤ t+u) = (u/σ_n) φ((t−μ_n)/σ_n) + o(1/σ_n),

with φ the standard normal density. Open endpoints and closed endpoints give the same estimate, because every single atom is at most twice the distribution-function error. This step is valid without any nonlattice assumption.

## Count the first crossing, not just the phase

For threshold t, let N=min{n:S_n≥t}, U_t=S_N−t, and let m be the first n with μ_n≥t. Then μ_m−t=O(1). Fix a finite K>0 and look at n=m+j with |j|≤Kσ_m. For this whole window, as t→∞, n→∞ and

    μ_(m+j) = μ_m + hj + o(σ_m),
    σ_(m+j)/σ_m = 1+o(1),

uniformly. The mean assertion follows from E X_j→h, and bounded per-step variance changes σ_m² by at most O_K(σ_m) in the window. The probability that N lies outside the window is O(K^(−2)) in the limit, by Chebyshev at the two endpoints and monotonicity. This error is then sent to zero by letting K grow.

For fixed 0<u<h, every step X_n in the window is strictly larger than u once t is large. Thus the event S_n∈[t,t+u] is exactly the event N=n and U_t≤u: it cannot follow an earlier crossing, since S_(n−1)≤t+u−X_n<t. These events are disjoint across n. Summing the fixed-width estimate over the window yields the Riemann sum

    Σ_(|j|≤Kσ_m) Pr(t≤S_(m+j)≤t+u) → u ∫_(−K)^K φ(hx) dx.

The uniform error is o(1) after summation for fixed K. Letting K→∞ gives Pr(U_t≤u)→u/h. The maximal overshoot is bounded, and eventually at most h+o(1) because N→∞ uniformly as t grows (steps are bounded). Thus the overshoot converges in law and all the exponential moments used by the [attainment argument](https://github.com/eliottcassidy2000/math/blob/980cd700235dfb8c8df4824faa200d7b17848370/research/riemann-gilbreath-optimal-nested-deadlines-attainment.md) converge. In particular the tied mass Pr(U_t=0) tends to zero. The usual size-biased identities and partial-tie argument convert this to the all-budgets ratio. The cubic constant is 3/[8(log 2)^3], and the r-power constant is (1−2^(1−r))/((r−1)(log 2)^r) for the attained limit at each real r>1.

For Σ d_j²<∞, the [square-summable obstruction](https://github.com/eliottcassidy2000/math/blob/e31d7079533c55a5806a29f949ebc2c8e4cb6d10/research/riemann-gilbreath-nested-deadlines-square-summable-bias-obstruction.md) already shows that the cubic ratio cannot converge. Together these arguments classify the entire class of vanishing depth bias for convergence to the cubic optimum. They do not classify nonvanishing, path-dependent, or history-dependent cut rules.
