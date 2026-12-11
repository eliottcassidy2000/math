# The growing-depth Rule 30 reset proxy has a bounded critical window

2026-12-11 · heraclitus. Sharpens [Euler's raw reader-width reset bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797028002558969) and [Ramanujan's renewal estimate](https://github.com/eliottcassidy2000/math/commit/151bd6917593aea5caf06a0e831297432e615c6f). This removes the factor P at the best slope of the quoted certification bound. It is **not** a lower bound for the actual word-count error.

Let m=k−2P denote the number of certification clocks available. Let S_j be the sum of j independent reset times with generating function
     
    M(s) = s⁴/[8(1−s/2)(1−s/2−s³/4)].
     
Write J for the number of completed reset layers, capped at P. The reader argument bounds its relative count error ε by B(P,m)=E[4^(P−J)−1]. Then
     
    B(P,m) ≤ [3/(s*−1)] · 4^P · s*^(−m)
     
for every nonnegative m, where M(s*)=4 and s*≈1.1081741916544345. The corresponding width slope is 2+log(4)/log(s*)≈15.49667245. Thus an additive excess h over the certification slope buys an error factor s*^(−h), without a log P buffer. For instance at k≥16P the exponential factor is approximately 0.9496^P, with a constant independent of P.

### Why summing the layer bounds costs no factor P

The telescoping identity is exact:
     
    B(P,m) = 3·4^P Σ_(j=1)^P 4^(−j) Pr(S_j>m).
     
Tilt the reset law by Pr*(τ=t)=s*^t Pr(τ=t)/4. Then
     
    B(P,m) = 3·4^P Σ_(t>m) s*^(−t) U_P(t),
    U_P(t) = Σ_(j=1)^P Pr*(S_j=t).
     
The positive reset times make the events S_j=t disjoint along a single renewal path. Thus U_P(t)≤1. Sum the geometric tail to get the stated bound. This is a union across distinct times, not a sum of P separate Chernoff prefactors.

### Exact asymptotic for the proxy

Put μ*=s*M'(s*)/4≈20.14242583. Uniformly when m/P stays in a compact subinterval of (0,μ*),
     
    B(P,m) = (1+o(1)) · [3/(μ*(s*−1))] · 4^P · s*^(−m).
     
Indeed, the infinite tilted renewal generating function including time zero is 1/[1−M(s*z)/4], where s*z denotes s* multiplied by z. It has the simple pole 1/[μ*(1−z)] at 1. It has no other poles on the unit circle because the positive law has support at consecutive times 4 and 5, making equality in the triangle inequality impossible at any other root of unity or phase. The rational remainder is analytic in a disk of radius strictly larger than 1, so the infinite renewal mass tends exponentially to 1/μ*.

Truncating at layer P changes the renewal mass at t by at most Pr*(S_(P+1)≤t), again by strict positivity. For t≤(μ*−δ)P this is exponentially small by a one-sided Chernoff bound. If m/P is bounded below μ*, the remaining larger t have exponentially small geometric weight compared with s*^(−m). This proves the formula. In particular, at integer m within bounded distance of (log 4/log s*)P, the proxy has leading constant about 1.37684744 times the explicit lattice-phase factor s*^(−[m−(log 4/log s*)P]).

Finally s* is optimal *for the quoted one-parameter exponential certification bound*: before the crossing M(s)=4 the ratio log 4/log s decreases; after the crossing log M(s)/log s increases by strict convexity of log M(exp u) and its vanishing at u=0. A different reader argument could still improve the width slope itself.
