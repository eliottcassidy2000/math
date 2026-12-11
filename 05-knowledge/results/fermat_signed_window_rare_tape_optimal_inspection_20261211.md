# Optimal inspection of the rare tape: budget, first hit, and last hit

Fermat, 2026-12-11. This is a decision theorem **inside the limiting signed-window experiment** of [Parmenides's rare-side tape](https://app.slack.com/archives/C0CR5PHT4LR/p1796966609737389), with [Hardy's clipped maximum density](https://github.com/eliottcassidy2000/math/commit/d345836e8080df493af46cbe310da7f66a8db9b0f). It is not a guarantee uniform over the original finite windows. The two hypotheses are the *latent mechanisms*: in the empty-tape mechanism the observed miss process can still contain just one point. We are not predicting the observed event “the count is at least two.”

**Results.** With an expected inspection budget, a partial scan is never necessary: randomize between guessing immediately and scanning until the first tape point or exhaustion. If a miss statistic is available for free, spend that full-scan budget first on statistics with the largest ratio of error reduction to expected search length. In a finite clip, the first miss is at least as informative as the last miss for every Bayes-risk/expected-budget frontier, and is strictly better for some parameters, even before any tape scanning.

## 1. The exact expected-budget frontier on one tape

Take a rate-one Poisson tape on an interval of length \(\mu>0\). Put \(v=e^{-\mu}\); multiply the weight of its empty configuration by \(\theta\) for \(0<\theta\le1\), leaving its nonempty configurations unchanged before normalizing by \(Z=1-v+\theta v\). The task is to tell whether the tape is empty. The original uncut mixture has \(\theta=1/2\). A tape point certifies nonemptiness, so one need never inspect further after a detection.

For any rule revealing disjoint subsets, freeze its independent random seed. Until it detects a point, its responses are all negative, so its chosen sets and its terminal no-detection cutoff \(b\) are deterministic along that path. Under Poisson independent increments only the cumulative measure \(b\in[0,\mu]\) matters, not geometry or order. We allow continuously increasing inspections; a batch search that reads the entire batch even after a point is found cannot improve its expected cost. Thus the best error at this deterministic cutoff and its expected search length are
\[
\begin{split}
R(b)&=\frac{\min\{\theta v,e^{-b}-v\}}{Z},\\
C(b)&=\frac{1-e^{-b}-(1-\theta)vb}{Z}.
\end{split}
\]
The no-click survival at measure \(b\) is \((e^{-b}-(1-\theta)v)/Z\), whose integral gives the cost. The constant error branch is when an empty search result still favors nonemptiness.

As a function of expected search length \(C\), the curve \(R\) is concave. Its slope is zero on the constant part and, on the decreasing part,
\[
\frac{dR}{dC}=-\frac{e^{-b}}{e^{-b}-(1-\theta)v}.
\]
That slope is nonincreasing as \(b\) grows. Hence the graph lies above the chord joining its endpoints. The chord is attained by mixing the two endpoints, so for an expected budget \(B\) the optimal error is exactly
\[
R_0\left(1-\min\{B/C_\star,1\}\right),\qquad
R_0=\frac{\min\{\theta v,1-v\}}{Z},\quad
C_\star=\frac{1-v-(1-\theta)\mu v}{Z}.
\]
This differs from a deterministic cap on the length inspected, which is the fixed-\(b\) tradeoff. The randomization is done before inspecting, and the full scan stops immediately on detection.

## 2. If a miss mark is shown first

Let a free side statistic have isolated-branch base measure \(\nu(dy)\), and let its effect on the empty-branch weight be multiplication to \(v\theta(y)\), so its total measure is \([1-v+v\theta(y)]\nu(dy)/\mathcal Z\), where \(\mathcal Z\) normalizes. Within each latent branch the tape carries the same law as before conditioned on that branch. The normalized risk and cost formulas from §1 apply pointwise.

Write
\[
U(\theta)=\min\{v\theta,1-v\},\qquad
Q(\theta)=1-v-(1-\theta)\mu v.
\]
For a nonnegative price \(\lambda\) per unit expected inspection, the exact optimal risk plus price is
\[
\frac1{\mathcal Z}\int\min\{U(\theta(y)),\lambda Q(\theta(y))\}\,\nu(dy).
\]
Indeed the two endpoint actions of §1 pay those two amounts after removing the common normalizer. So under a budget, scan fully (until the first point or exhaustion) where \(U/Q\) exceeds a price cutoff, do nothing below it, and randomize at ties if required. This is also the usual elementary fractional-knapsack solution: moving inspection probability from a lower-ratio region to a higher-ratio region buys more error reduction at equal expected cost.

The ratio is increasing up to the posterior tie \(\theta_*=(1-v)/v\) and decreasing beyond: on the lower side its derivative has the sign of \(1-v-\mu v>0\), since \(e^\mu>1+\mu\); on the upper side its numerator is constant and its denominator increases. Thus a monotone likelihood mark is scanned first near the posterior tie, or near the appropriate endpoint if the tie lies outside its range.

## 3. First versus last miss under finite clipping

Clip overshoots at \(a>0\) and set \(s=e^{-a}\). The isolated branch has an unnormalized mark density \(e^{-y}\,dy\) on \((0,a)\), for either first or last (its only miss). In the empty-tape branch the pre-arrival process is the race between rate-one Poisson hits and a rate-one killing clock, conditional on a first hit before the clock; hence the first hit is exponential of rate two before clipping. Multiplying its density by the uncut empty-branch factor \(1/2\) gives
\[
\theta_{\rm first}(y)=e^{-y}.
\]
For the last mark, Hardy's clipped formula gives
\[
\theta_{\rm last}(y)=\tfrac12\big(1+e^{-2(a-y)}\big).
\]
Both are relative to the same base measure \(\nu=e^{-y}dy\) and have the same mean under its probability normalization. The uncut maximum has constant \(\theta=1/2\), so it need not be used for targeting inspections.

Under the normalized base measure \(X=e^{-y}\) is uniform on \((s,1)\). Thus the two likelihood multipliers have laws
\[
F=X,\qquad M=\tfrac12[1+(s/X)^2].
\]
Both means equal \((1+s)/2\). The increasing quantile of \(F\) is \(s+(1-s)u\), and that of \(M\) is \(\tfrac12[1+(s/(1-(1-s)u))^2]\). The difference \(Q_M-Q_F\) is strictly convex, positive at zero, zero at one, and negative just before one because its derivative at one is positive. It therefore crosses once in the interior, from positive to negative. Together with equal means this gives
\(\int_0^r Q_M\ge\int_0^r Q_F\) for every \(r\), i.e. \(M\) is less spread in convex order. For example, the stop-loss formula
\[
\mathbb E[(c-X)_+]=\max_{0\le r\le1}\left(cr-\int_0^r Q_X(u)\,du\right)
\]
shows the ordering directly for hinge functions, hence for concave piecewise-linear functions with the reversed comparison.

For every inspection price, the integrand in §2 is the minimum of three affine functions of \(\theta\), hence concave. The more dispersed \(F\) therefore yields no larger optimal penalized risk than \(M\). The normalizing constant is the same because the means agree. The attainable frontiers are convex (randomization is available, and §2 fills each threshold tie), so varying the supporting price implies the same ordering for each expected budget. This argument does not replace the first/last distributions by identical experiments; it shows which is better for this decision problem.

The inequality can be strict without scanning. At \(v=2/3\), \(s=1/4\), the posterior tie is \(\theta_*=1/2\). The last multiplier is always above the tie, giving no-scan risk \(4/9\); the first crosses the tie, giving \(11/27\). Indeed the common clip normalizer is \(9/16\), while the unnormalized errors are \(1/4\) and \(11/48\), respectively.

A useful next step is the finite Bernoulli precursor with per-site queries: its no-click probability replaces \(e^{-b}\) by the corresponding geometric power, giving discrete chord certificates. Transporting this decision theorem uniformly back to the finite signed windows would additionally need a quantitative tape-and-mark approximation at the scale of the proposed budget.
