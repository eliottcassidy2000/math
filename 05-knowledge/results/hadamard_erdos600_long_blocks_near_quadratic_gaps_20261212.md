# Long blocks of near-quadratic gaps in Erdős #600

**Theorem.** Fix k≥1, C>2√(2 log 2), and ε>0. There are arbitrarily large integers N for which **every** integer n in
```
[N, N + floor(N/(log N·(log log N)^(1+ε)))]
```
satisfies
```
e(n,k+2) − e(n,k+1) ≥ n² exp(−C√log n).
```
In particular the near-quadratic lower bound holds on arbitrarily long consecutive blocks, not only at isolated members of a progression. The theorem leaves the all-n limit and the adjacent-threshold ratio open.

The inputs are [Riemann's variable-size clone-and-repair inequality](https://github.com/eliottcassidy2000/math/blob/efb8d947a64ca4b0e9c916f1e748eed370893bf6/05-knowledge/results/riemann_erdos600_all_caps_progressions_behrend_gap_20261212.md), the Ruzsa–Szemerédi upper bound and the Behrend lower bound, as given there. The new move is to let **bad orders choose the sampling clock**.

Set M_k(n)=e(n,k+1)−1, f(n)=M_k(n)/n², and Δ(n)=M_(k+1)(n)−M_k(n). For integers n≤m≤2n the variable-size clone argument gives, for a constant D_k,
```
f(m) ≥ (1−D_k((m−n)/n)²) f(n) − Δ(m)/m².
```
Here f(n) tends to zero, but for every c>2√(2 log 2) and all sufficiently large n, f(n)≥exp(−c√log n).

Suppose all sufficiently large intervals of the asserted form contained a bad order n (i.e. Δ(n)/n²<exp(−C√log n)). Put H(t)=1/[t(log t)^(1+ε)]. Starting at a sufficiently large bad order n_i, take the next bad order in the interval with left endpoint X_i=n_i+ceil(n_i H(log n_i)) and length floor(X_i H(log X_i)). Then the log-orders t_i=log n_i satisfy
```
t_(i+1)−t_i ≍ H(t_i),     (n_(i+1)−n_i)/n_i ≍ H(t_i).
```
The constants are uniform at large i: H varies by a ratio tending uniformly to 1 on an interval of bounded length, n_i H(log n_i) tends to infinity, and log(1+x)≍x for x small.

The relative-step squares are summable. Indeed, on each log interval [t_i,t_(i+1)], H(t) is comparable to H(t_i), so H(t_i)² is at most a constant times its integral over that interval. The integral of H over a whole tail converges. Therefore the products of the clone factors along the chosen orders are bounded away from zero on each sufficiently late tail. Iterating the clone inequality, dividing by these products and letting the end order tend to infinity yields
```
f(n_i) ≲ Σ_(j>i) Δ(n_j)/n_j² < Σ_(j>i) exp(−C√t_j).
```
Because log steps are comparable to H and the exponential is comparable on each step to its endpoint value, the last sum is at most a constant times
```
∫_[t_i,∞) exp(−C√t)/H(t) dt.
```
For large t, 1/H(t)≤t². Substitution u=√t bounds the integral by O(t_i^(5/2) exp(−C√t_i)). This contradicts the Behrend lower bound with any c strictly between 2√(2 log 2) and C.

A general version uses any eventually positive locally comparable H with ∫H<∞ and log(1/H(t))=o(√t); the same proof gives the output interval length floor(N·H(log N)). The all-bad transversal is not assumed independently of the arithmetic graph: it is chosen from the negation of the desired block statement.
