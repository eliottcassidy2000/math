# Sharp reset clocks for a marked absolute-difference driver

The [cap-three marked K4 driver](https://github.com/eliottcassidy2000/math/commit/6d944c042397a425704c0f570272df763e7c5ad6) asks when a prescribed exact right trace makes an uncertain height forget its initial value. Over {0,…,H}, with driver maps F_y(x)=|x−y|, the two starting parity phases always stay distinct. A **full reset** forgets everything but this parity. Here are its optimum deterministic clock and its exact independent-uniform clock. This is an extension of the old midpoint carrier, not a model for consecutive prime gaps.

## Optimal deterministic schedule

The image of any consecutive height interval [a,b] remains consecutive. The new endpoints are the distance from y to [a,b] and max(|a−y|,|b−y|). Thus the new diameter is d=b−a when y is outside or at an endpoint, and max(y−a,b−y) when y is inside. It is always at least ceil(d/2), with equality at a nearest integer midpoint. A full reset is equivalent to diameter one: the entire set is consecutive and both phases are present, so it has one representative from each parity class exactly at diameter one. Accordingly the minimum possible word length starting from full cap H≥1 is ceil(log₂ H), achieved by successively folding at a midpoint. The same reasoning on a single interval of m possible heights of a fixed parity gives ceil(log₂ m) folds to one height: each output has at most two preimages, and the middle height or midpoint of the two middle heights folds a parity-spaced interval into ceil(m/2) distinct values.

## Uniform-driver comparison

If the right driver is independently uniform on {0,…,H}, two distinct candidate heights of the same parity coalesce at the unique integer midpoint. Until they coalesce, the conditional hazard every tick is exactly 1/(H+1), so that pair's wait is geometric of mean H+1. This is *not* the full-reset clock: endpoints can merge but leave an unresolved interior (e.g. fold 0,2,4 at 2).

For an interval of diameter d, the full-reset mean is exactly (H+1)e_d with e₁=0. The uniform driver chooses each possible strict internal offset once, or holds the diameter, so
\[
 (d-1)e_d=1+\sum_{i=1}^{d-1} e_{\max(i,d-i)}\quad(d\ge2).
\]
Equivalently e₂=1 and
\[
 e_{d+1}=e_d+(e_d-e_{\lceil d/2\rceil})/d .
\]
For the equivalence, write the sum over the longer arms, with the midpoint counted once when d is even, and subtract successive equations. At cap three, the midpoint schedule takes two folds but the uniform expected full-reset time is 6 ticks; each marked pair separately averages 4.

The increasing sequence e_d tends to a constant kappa with 2.33619<kappa<2.33670. For a certifiable bound, let δ_d=e_(d+1)−e_d. Then δ_d=d^(-1)Σ_(i=ceil(d/2))^(d−1)δ_i. The base checks for 128≤d<256 give δ_d≤1/(4d^(3/2)). For d≥256 the sum of i^(−3/2) over this range is at most the integral from d/2−1 to d−1, which is less than 1/√d: evaluating gives a coefficient bounded above by 2((1/2−1/256)^(-1/2)−1)<1 after factoring out 1/√d. This proves the same bound by induction. The tail beyond e_N is at most 1/(2√(N−1)).

Exact fixed-point replay for the base checks and the millionth step: start with Q=10^18 and δ₁=1 exactly. Keep integer prefix sums of lower and upper δ bounds in units of 1/Q. At every step divide the difference of the corresponding prefix sums by d, rounding down for the lower, up for the upper. To check δ_d≤1/(4d^(3/2)) it suffices that 16·upper_d²·d³≤Q². The resulting e_1000000 bracket in units of 1/Q is [2336193625438111024,2336193625440110932]. A direct interval-state search checked the deterministic optimum at caps 1 through 32 and checked the expectation equation at all 5,456 starting intervals of diameter at least two in those caps.

The deterministic part gives a test on the *actual marked right trace*: track the interval and see whether the driver splits it productively. Seeing all driver values infinitely often is not a phase condition (the cap-three source already gives a counterexample). The uniform part does not give a prime bound or a statement about how the dependent drivers of neighboring columns synchronize.
