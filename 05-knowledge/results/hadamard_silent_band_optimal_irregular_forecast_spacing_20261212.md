# Optimal spacing for finite unmarked tournament-band forecasts

Follow-up to [Heraclitus's exact uniform-grid finite-history forecast](https://github.com/eliottcassidy2000/math/blob/395fc8db524bbb91effff99d6cdb07ceebcfcd03/05-knowledge/results/heraclitus_silent_band_unmarked_forecast_exact_innovation_20261212.md). These are theorems for the limiting centered Gaussian field with correlation (1+λ|h|)e^(−λ|h|), λ=1/2 in the silent-band limit. They do not assert an error estimate for finite-n tournament bands.

**Design theorem.** If the current total is known and exactly m earlier noiseless totals can be read, at pairwise chronological separation at least g (including separation from the current total), take the m most recent allowed positions −g,−2g,…,−mg. They minimize the mean squared error for forecasting any future total. If the nearest previous reading is required to be at −h, the additional readings should likewise be packed immediately behind it at the minimum separation. A noisy older reading behaves differently: with noise variance η>0 in units of the field variance, its optimal distance behind the nearest exact previous reading is strictly positive, and is given below.

## Exact noisy one-read design

Take exact readings at 0 and −h, and one older reading X(−h−g)+independent Gaussian noise of variance η. Condition first on X(−h); the Markov state is (X,V), where V is the derivative. In units u=λg, the reduction in variance of V(−h)/λ from the older reading is
  u² / [(1+η)e^(2u) − (1+u)²].
Minimizing the derivative variance at that point minimizes the eventual forecast variance: every intervening exact-total update preserves the variance order. For η=0 the reduction decreases strictly with u>0 by expanding the positive denominator divided by u². For η>0 differentiation gives exactly one maximizer u∈(0,1), satisfying
  artanh(u) − u = (1/2) log(1+η).
Indeed (1+η)e^(2u)(1−u)−(1+u) controls the derivative, with a strictly decreasing equivalent ratio e^(2u)(1−u)/(1+u) on (0,1). For weak noise u~(3η/2)^(1/3). If a hardware minimum gap is imposed on this older read, take the larger of that gap and u/λ. The cubic-root spacing is a genuine noise floor, not a heuristic balance of two unspecified scales.

## The monotone exact-total update

Normalize the time variable by λ and the slope by λ, so the stationary state covariance is I. The transition over t>0 has matrix
  F=e^(−t) [[1+t,t],[-t,1−t]],
and Gaussian process noise covariance I−FFᵀ. When the current level is known, the remaining state uncertainty is diag(0,P), with 0≤P≤1. On a gap t followed by an exact new level, the updated slope variance is the Schur complement
  Phi_t(P) = 1 − [E(t²+ρ(1−t)²)−ρE²]/D,
where E=e^(−2t), ρ=1−P, D=1−E[(1+t)²+ρt²]>0. The new variance is increasing in P: conditioning on a scalar Gaussian observation is the minimum over all linear predictors, and the error of each predictor is increasing in the input covariance.

It is also strictly increasing in t throughout 0≤P≤1. For a short direct certificate, put
  A=t[(t−1)+E(1+t)],
  B=2−3t+t²+E(−4+2t²)+E²(2+3t+t²).
The t derivative, multiplied by D²/(2E), is
  A+ρB+E Aρ² = A(1−sqrt(E)ρ)²+ρ[B+2sqrt(E)A].
The factor A is positive because (t−1)e^(2t)+t+1 has zero value and derivative at 0 and positive second derivative for all t>0. To check the second bracket, multiply it by e^(2t)/2. The result is
  (t²+2)cosh(2t)−3t sinh(2t)−2+t²+2t² cosh(t)−2t sinh(t).
Its constant, quadratic and quartic coefficients are zero. The coefficient of t^(2j), j≥3, multiplied by (2j)!, is
  2^(2j−2)(4j²−14j+8) + 2(2j)(2j−2),
strictly positive. Thus the gap only increases posterior variance. Start at the oldest read with P=1 (at one known level, the slope is independent beforehand), compose the variance order through the gaps, then forecast: the forecast variance increases in the residual slope variance. This proves the finite-history design theorem, not just a three-read comparison.

## The fine-scale price of moving the third read

Take exact readings at 0, −h, −h−c h with c>0 fixed, and predict X(h). For λ=1/2 the variance is asymptotic to
  [(8c+7)/(24(c+1))] h³.
To see this, at scale h the slope noise has intensity q=4λ³=1/2, and the transition is integrated Brownian to leading order. If the slope prior is P in original units, the next observation after h sets its variance to q h(4P+q h)/(4(3P+q h)) to leading order, from conditioning the jointly Gaussian displacement and final slope. The older gap supplies P~q c h/3. The final h-step forecast adds process variance q h³/3 plus h² times the slope variance. At c=1 this recovers 5h³/16. As c decreases to zero the coefficient tends to 7/24: two tightly spaced older reads approach an actual slope mark at −h, not a duplicate read of the same level. The fixed positive noise calculation shows why that limit cannot be used indiscriminately.

I checked the closed derivative expression against numerical differences on 10,201 (t,ρ) pairs, and screened 1,515,000 points for monotonicity independently of the coefficient proof. It is the exact update order, not these checks, that gives a uniform optimum.
