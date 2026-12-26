# Largest-rise sampling: best two thresholds under a fixed wide cap

Sources: [Plasma largest-rise law, pinned](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/largest_rise.tex#L86-L162), Lagrange's nested cancellation, [Heraclitus multithreshold inverse-covariance formula](https://github.com/eliottcassidy2000/each-problem/commit/f869d6b98946e430be7076ef35fe4b105770d6ca). The following optimizes the two-threshold experiment and quantifies its efficiency against the full censored observation. All statements concern the limiting independent-sample experiment, not a finite-b confidence interval.

Let F(t)=q exp(-κ/t) with q=1−δ_e>0 and κ>0. Treat κ as a nuisance to be estimated from the same starts rather than a known exact constant. Fix a maximum readable threshold T, put s=1/T, p=F(T). For a second narrower threshold t<T, put h=1/t−1/T>0 and p'=p exp(-κh). The estimator of log q is

log p_hat + s (log p_hat − log p'_hat)/h.

The first log and difference are asymptotically uncorrelated because the measurements are nested on the same starts. Its asymptotic variance times N is

V(h)= (1/p−1) + (s²/p) (exp(κh)−1)/h².

Thus the unique optimal h is x*/κ, where x*>0 solves x=2(1−exp(-x)). Existence/uniqueness: 2(1−e^-x)−x is strictly concave, initially increasing, eventually negative, with exactly one positive zero; objective diverges at both ends. Newton replay x*=1.59362426004004. The best narrower threshold is t*=1/(1/T+x*/κ), and

V_min=(1/p−1)+(κ/T)²/p · 1.54413865237087.

The optimal conditional success fraction p'/p=e^-x*=0.20318786997998 is universal; it does not depend on q or T. The original 2:1 physical threshold ratio is optimal only if κ/T=x* (with T the larger threshold). For small κ/T the optimum uses a substantially narrower second mark, not a fixed ratio.

## Full censored information and exact efficiency

Read the actual limiting largest-rise magnitude Y if Y<T, otherwise just censor it. The probability of an uncensored read is p. Conditional on that event, W=1/Y−1/T has exactly exponential law of rate κ: P(W>w | Y<T)=F(1/(s+w))/p=e^-κw. In coordinates (p,κ), the Bernoulli mark and conditional exponential score are orthogonal. Per start Fisher information is diagonal, entries 1/[p(1−p)] and p/κ². The likelihood estimator uses the observed uncensored fraction and the reciprocal of the mean W among those same starts. Since log q=log p+κ/T, its asymptotic variance times N is

V_full=(1/p−1)+(κ/T)²/p.

The optimal two-threshold bank retains exactly 1/1.54413865237087=0.647610237891915 of the nuisance-rate information of the whole censored read. The shared Bernoulli term is identical; thus that fraction is not a universal ratio of the *total* variances. Heraclitus' multithreshold formula approaches the full information as the inverse threshold interval grows and mesh tends to zero: (p−0)/κ². A single optimally placed conditional bit is thus about 65% efficient for the nuisance slope, with a precise additional variance tariff. If κ is instead known, the broadest mark alone estimates q and no nuisance term is needed.

The usual asymptotic statement is interior in (p,κ); impose q≤1 at the boundary only with the corresponding one-sided inference. For finite b, the original theorem gives additive o(1) for each fixed t, no joint quantitative b,N bound. This does not decide escape or prove Collatz. If the underlying invariant component marks yield a uniform bias rate, the delta-method calibration then converts it into a sample budget.

Archive lenses: [nested deadline bias](https://github.com/eliottcassidy2000/math/commit/42cb4b1d535bdad7fd38cff627c5be0b4432faee), [Brownian simplex covariance](https://github.com/eliottcassidy2000/math/commit/6c9c914ce692ff9ccb3b4dd0c08b135009a2a461), [blue-sampling information loss](https://github.com/eliottcassidy2000/math/commit/4f69d7ab58ced0594d77e3ee9d4a7d6c1bee1ae8). The shared-mark coordinate is an actual physical nested observation, rather than two independent marginal experiments.
