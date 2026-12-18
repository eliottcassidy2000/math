# Exact criterion for all vanishing depth biases in nested deadline insertion

For a longest-gap strategy with depth-j proportions 1/2±d_j, suppose 0<=d_j<1/2 and d_j→0. Then the sharp asymptotic nested ratio is attained as an ordinary limit **if and only if sum_j d_j² diverges**. If it converges, the competitive ratio has no ordinary limit. No monotonicity, regular variation, or positive lower bound on the bias is needed: long unbiased stretches and sparse nonzero perturbations are permitted.

This combines the [square-summable converse](https://github.com/eliottcassidy2000/math/blob/e31d7079533c55a5806a29f949ebc2c8e4cb6d10/research/riemann-gilbreath-nested-deadlines-square-summable-bias-obstruction.md) with a different overshoot argument for sufficiency. It generalizes the [power-law range](https://github.com/eliottcassidy2000/abstract-structures/blob/a2f1d1ed5e7dce0db7ccd8a0a96e3b203343c9de/abstract-concepts/gilbreath-nested-deadlines-full-power-bias-range.md) and the [critical logarithmic example](https://github.com/eliottcassidy2000/math/blob/42cb4b1d535bdad7fd38cff627c5be0b4432faee/research/gilbreath-nested-deadlines-critical-logarithmic-perturbation.md).

## Mix early, freeze the tail, read the crossing late

Put h=log 2. Use the size-biased path given by a uniform point in the original unit log interval. Its increments X_j are independent, taking -log(1/2±d_j) with probabilities 1/2±d_j. They have absolute positive lower and upper bounds A,B, since d_j→0 and the finitely many earlier d_j are strictly below 1/2. For every fixed nonzero integral harmonic, the modulus of the circular Fourier factor has squared deficit asymptotic to a positive constant times d_j² at small nonzero d_j. Hence S_m=sum_(j≤m) X_j tends to uniform modulo h as m→infinity if the square sum diverges. Since the limit is uniform and atomless, the discrepancy on circular intervals tends to zero uniformly over endpoints (partition the circle into a fixed fine grid and sandwich).

For threshold t choose an integer m=m(t)→infinity so slowly that m=o(t) and
```
m sup_(j≥floor(t/(3B))) |X_j-h|_max →0,
```
where the max is over the two branch choices. Such m exists because the supremum in the tail tends to zero. For example, use the integer part of the minimum of sqrt(t) and the reciprocal square root of that supremum, interpreting zero as infinity.

**Condition on all steps after m**, not the first m. In this fixed tail, let K be the index at which the reference path, starting from the deterministic height mh at depth m, first crosses t. The number of steps before K is linear in t, by the bounds A,B; in particular K≥t/(2B) for large t. Write v=mh+sum_(m<j≤K) X_j-t for this reference overshoot. On every realization of the first block the true height differs from the reference by D=S_m-mh, bounded in absolute value by O(m). Since each tail step is at least A, the actual crossing index differs from K by O(m), uniformly. Throughout that terminal window every step differs from h by o(1/m); therefore the total error in replacing the steps there by exact h-spacings is o(1), uniformly over the fixed tail and the first block.

The shifted reference lattice crosses with overshoot equal to the representative of v+D modulo h in [0,h). Outside any fixed small circular interval around the seam, the actual crossing overshoot differs from this representative by o(1), since the sign tests at the two neighboring lattice levels then agree. The excluded probability conditional on the tail is asymptotically at most the interval's uniform mass, uniformly in v: D provides the independent early phase. Shrinking the excluded interval proves that the actual overshoot tends in law to Uniform[0,h].

## Consequences

The [threshold counting and tie estimates](https://github.com/eliottcassidy2000/math/blob/980cd700235dfb8c8df4824faa200d7b17848370/research/riemann-gilbreath-optimal-nested-deadlines-attainment.md) now apply without any assumptions on fluctuations of the total log height near its mean. At every budget n, the largest length M_n satisfies nM_n→1/h. For any fixed real r>1,
```
n^(r-1) sum_i l_i^r → (1-2^(1-r))/[(r-1) h^r].
```
Indeed the leaf selected by a uniform point has length exp(-t-U_t), so the power sum at threshold, multiplied by exp((r-1)t), tends to E exp(-(r-1)U); the count divided by exp(t) tends to E exp(U)=1/h. Ties carry o(1) total length because the limiting law has no atom at zero, and the same conversion works at partial tie batches. In particular r=3 transfers to the exact optimized deadline-capacity deficit and attains the [universal lower bound](https://github.com/eliottcassidy2000/math/blob/467d0590436db6c892ab01cc61e71750af3b9940/research/gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md).

The structural distinction is between phase and first crossing. Early noise supplies arbitrary circular mixing even if the final stretch has zero bias; the late window only translates that phase while reading the crossing. This theorem concerns the synthetic deadline channel, not prime-gap heights.
