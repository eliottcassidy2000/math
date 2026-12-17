# A Pascal tube's second-scale phase fills [0,1−1/e]

Use the [exact small-copy tube theorem](https://github.com/eliottcassidy2000/math/blob/e5172abfe11ce4ee660f05c7f8898c1f80fecd9d/research/gilbreath-pascal-slack-small-scaled-sum-exact-tube.md) and the [gap asymptotics](https://github.com/eliottcassidy2000/math/blob/4fa29556b672056e214c3a7866a1bdf1db236378/research/ramanujan-gilbreath-pascal-slack-exact-gauge-and-microscopes.md). Write S for the slack set, L for its diameter, t=λL, and V(t) for the length of S+[0,t] (equally of S+λS for small t). Let N be the last index with δ_N>t. The second-scale reading
```
N · [V(t)/((N−1)! T_N) − 1]
```
has exactly the full interval [0,1−1/e] as its set of limit points. This normalization does not have a single second-order coefficient.

The exact formula V(t)=(N−1)!(T_N+t) makes the reading Nt/T_N. On t∈[δ_(N+1),δ_N) its range is [Nδ_(N+1)/T_N,Nδ_N/T_N). The upper endpoint tends to b=1−1/e by T_N∼K_N and δ_N∼bK_N/N. The lower endpoint tends to zero by K_(N+1)/K_N∼1/N. Every interior value is achieved within every sufficiently late rung, and the endpoints are limits in the same rungs.

There is also a probabilistic version without an arbitrary choice of subsequence. If t is uniform on the indicated rung, its second-scale reading converges in law to the uniform distribution on [0,b], since it is affine in t. If t is instead uniform in log t within the rung, the reading converges in probability to 0, while for 0<x<b the probability of exceeding x is asymptotic to log(b/x)/log N. This follows directly by taking the logarithmic length of the portion with t>xT_N/N and using δ_N/δ_(N+1)∼N. Sampling the same sequence of rungs with different physical weights therefore gives genuinely different phase statistics. No claim concerns actual prime folds.
