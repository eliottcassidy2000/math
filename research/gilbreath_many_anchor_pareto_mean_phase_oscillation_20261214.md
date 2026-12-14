# The mean anchor cost has a nonconstant periodic rounding term

This complements the independent [exact rounding results](https://github.com/eliottcassidy2000/math/blob/359510340d3d9b8697f7c946e745a911574dd725/research/gilbreath_many_anchor_pareto_exact_volume_and_rounded_stable_law_20261214.md) and [Heraclitus's replay](https://github.com/eliottcassidy2000/math/blob/2c69966060e015f26b71337eafedc0d8db1a660e/research/heraclitus_gilbreath_pareto_anchor_exact_rounding_20261214.md). Use k independent Pareto(1) marks, condition on all being ≤λk, and let N_k be the fewest bins of capacity λk. With Z_λ as in the rounded stable law, let φ_λ be its characteristic function. Then

    E N_k = (log k + log λ)/λ + b_λ((log k)/λ) + o(1),

where the real, 1-periodic function is

    b_λ(t) = 1/2 + Σ_(m≠0) φ_λ(2πm/λ) exp(2πimt)/(2πim).

The series converges absolutely and b_λ is genuinely nonconstant: the first coefficient is nonzero since φ_λ is the exponential of a finite integral. In particular the O(1) phase is not just a defect of stating distributional convergence along subsequences.

## Expectation needs more than high-probability exactness

Normalize all item sizes by k. The total normalized mass S/k has mean log(λk)/(1−1/(λk)) and bounded variance. For the mass L above normalized threshold (log k)^−2, the mean is O_λ(log log k). Its positive exponential moments at each fixed t satisfy log E e^(t L) = O_(t,λ)(log log k): each summand lies in [0,λ], so exp(tu)−1≤t exp(tλ)u and independence applies. The centered total S/k−log k has bounded negative exponential moments at each fixed t>0 by the same truncated integral used for its characteristic function (replace it by −t).

Choose a small fixed a>0. By exponential Markov, except with probability O_(A,λ)(k^−A) for any fixed A, L≤a log k and S/k≥(1/2)log k. The first-fit argument then implies at most 2a log k/λ+1 bins are opened in the large-item stage and at least (1/2)log k/λ eventually, so the last opening is on a small item. Its normalized size is at most (log k)^−2 there. On that event the first-fit bin count B obeys B−1<S/(λk)+(B−1)/(λ log²k), and B has second moment O_λ(log² k) by B≤2S/(λk)+1. Therefore the mean positive slack in this inequality tends to zero, with the exceptional contribution controlled by Cauchy–Schwarz. Since B=ceil(S/(λk)) with probability tending to one, E[B−ceil(S/(λk))]=o(1). The optimum is sandwiched between the same volume ceiling and B.

## Read the rounding phase

The variable S/(λk)−(log k)/λ converges to Z_λ/λ. The function ceil(u)−u is bounded and discontinuous only at integers; each shifted limiting variable has a density. A subsequence argument gives the periodic bias b_λ at the current deterministic phase, not merely at a fixed phase. The Fourier coefficients of 1−fractional part away from integers are 1/(2πim) for m≠0 and mean 1/2. Taking expectation against the limiting density gives the displayed series (e.g. first use the Fejér means). Exponential decay of φ_λ makes it absolutely convergent.

This is for furnished Pareto marks and the iterated prime-sieve order of limits. It is not an expectation theorem for a growing collection of actual fold-selected prime addresses.
