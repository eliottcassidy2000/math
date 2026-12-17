# The far-edge twin rectangle has a complete delay dichotomy

[Gauss’s far-edge cross rectangle](https://github.com/eliottcassidy2000/math/blob/c0fc9c6ff9149509f0a5ac31c4937532b02f411b/research/hardy-littlewood-parallel-quadruples-far-edge-cross-rectangle.md) locks its early scale to β^k to force two signed delay paths to meet. For monotone counting functions the lock is unnecessary except for one precisely described rational resonance.

Fix 0<α<β<1, let H=−log β and K=−log α, and let s₂=2C₂. Assume the usual upper-bound scale A(X)≪X/log²X (available for the actual twin count) and the far-edge rectangle asymptotic
```
A(αX) [A(X)−A(βX)] ∼ s₂² α(1−β) X²/log⁴X.
```
As in the source note this is one explicitly specified four-prime aggregate, still open for actual primes. It implies full twin Hardy–Littlewood, hence the subquadratic triangle deficit, whenever **K/H is irrational** or **K/H=p/q in lowest terms with q odd**. If q is even the implication fails for general monotone integer counting models obeying the same upper bound. The result applies to arbitrarily far-edge choices exactly as in the original rectangle.

## Two signed paths and a one-sided modulus

Set a(X)=A(X)log²X/(s₂X) and u(t)=log a(e^t). The assumed rectangle and upper bound imply a is bounded both above and away from zero for all sufficiently large X. Its recurrence and logarithmic form from Gauss’s argument are
```
a(X)=β a(βX)+(1−β)/a(αX)+o(1),
u(t)=w_t u(t−H)−(1−w_t)u(t−K)+o(1),    δ≤w_t≤1−δ.
```
There is also a one-sided control, with no smoothing and without assuming uniform continuity:
```
u(s') ≥ u(s) − (s'−s)   for all large s'≥s.
```
Indeed log A(e^s) and 2 log s are nondecreasing, and only the term −s decreases. This controls the correct sign of a near meeting between two paths.

Take n≥1 and m≥1 odd with |nH−mK|<min(H,K). Unroll the signed recurrence into a binary tree stopped the first time the accumulated delay reaches min(nH,mK). Both the all-positive n-step path and the all-negative m-step path are leaves: their penultimate delays lie below the stop. Their coefficients have opposite signs and absolute values at least δ^max(m,n). The sum of absolute path coefficients **before** combining any identical address is one, and the finitely many o(1) errors remain o(1).

Let M=limsup|u(t)|. For an upper bound choose nH≥mK. The two named leaf values satisfy u(t−nH)−u(t−mK)≤nH−mK. Extract the smaller absolute coefficient λ_t from their signed combination; the extraction replaces at most 2λ_t M in the naive upper bound by λ_t(nH−mK), while λ_t≥δ^max(m,n). Hence if M>0 and the lag difference is <M, this uniformly lowers the limsup upper bound below M. For a lower bound choose nH≤mK; then u(t−nH)−u(t−mK)≥−(mK−nH), and the same argument lifts the liminf lower bound above −M. This contradicts the definition of M. For irrational K/H, the odd multiples are dense modulo H, so choose near meetings from both sides with lag <min(H,K,M); the choice is fixed during passage to limsup. If K/H=p/q with q odd then n=p,m=q give an exact meeting, valid for both signs. No claim of a uniform stability constant over irrational ratios is needed.

## The exceptional rational regimes really are exceptional

Suppose K/H=p/q reduced and q even, so p odd. Put d=H/q=K/p. The synthetic profile u(t)=γ cos(πt/d) satisfies u(t−H)=u(t), u(t−K)=−u(t), and consequently a(X)=exp(u(log X)) satisfies the nonlinear normalized recurrence *exactly*. For sufficiently small γ>0, the model A(X)=s₂X a(X)/log²X is strictly increasing eventually and increases by less than one per integer step; floor at integers and extend by steps. The rounding and the fixed log shifts perturb the rectangle only by o(1) in normalized units, but the cumulative main term still fails. This is a countermodel to a purely Tauberian inference, not a counterexample concerning primes.

This identifies exactly which pair of delays needs a second test. The [two-window Pell recovery](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md) uses a related but reversible finite-window comparison; the [directed taper holonomy](https://github.com/eliottcassidy2000/math/blob/82a969567b4d71ef71f0c100e11e45d4ca60bf07/research/hardy-littlewood-directed-window-holonomy-tournament.md) keeps signed transport along actual relations; [the long-lag Chowla reduction](https://github.com/eliottcassidy2000/math/blob/b3d1ddb827bf57beb54ac3be6aa622f2eb8b30f5/research/twin-chowla-prefix-energy-long-lags-four-point-crt.md) proposes a separate arithmetic cancellation input. The argument here contracts a count discrepancy only after the specified far-edge prime aggregate is supplied.
