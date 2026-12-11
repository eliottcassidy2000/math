# Every finite ordinary Collatz readout has an exact periodic drift

For the [fixed-positive-sign ternary inverse game](collatz_ternary_exact_lookahead_games_20261211.md), fix d retained digits and one new revealed digit. Let M=3^d, N=2M, K=2M/3; write V_n for the exact n-strip value function on the K retained units, starting at V_0=0. Then there always exist h,ℓ,c with ℓ≥1 and V_(n+ℓ)=V_n+c for every n≥h. In particular **the optimal asymptotic rate at every finite precision is a rational number**, with reduced denominator at most K. Both players have deterministic stationary optimal strategies for the asymptotic cost, with bounded error at every horizon. This is not Collatz convergence and does not assert a rational full-information limiting slope.

## Finite-state period without a guessed exponent cutoff

At a retained state y, the adversary chooses any lift v mod 3M. For any prescribed retained unit z, the post-doubling unit 1+3z is reachable by a **positive** gap e≤2M, since 2 generates the entire unit group modulo 3M. This gap gives a valid strip to z. Therefore for any terminal vector A and the one-strip Bellman operator F,
```
 1+min A ≤ F(A)(y) ≤ 2M+min A.
```
The upper bound is uniform over all three adversarial lifts. It follows that every V_n has span at most 2M−1, hence V_n−min V_n is an integer vector in a fixed finite set (at most (2M)^K possibilities). Translation equivariance makes iteration deterministic on these normalized vectors, so a repeat yields the claimed exact translation identity and propagates to all later horizons. This proves termination of a complete exact cycle search; using a fingerprint only helps propose an equality and does not prove one.

## Constructing the stationary certificate, and bounding the denominator

Put p/q=c/ℓ in lowest terms and let F_q use cost q times the gap. The vectors W_t=qV_(h+t)−pt for 0≤t<ℓ are cycled by the monotone map Q=W↦F_q(W)−p. Their pointwise minimum U is a supersolution Q(U)≤U and their pointwise maximum L a subsolution Q(L)≥L. Shift L down by an integer constant so it lies below U. Iterating from U gives a descending integer sequence bounded below by that shifted L, so stabilizes at an integer vector W with F_q(W)=W+p. Conversely any such vector certifies the rate. The same one-step bound shows span(W)≤q(2M−1).

For every lift, pick a controller action with q e+W(next)≤W(y)+p; it exists because the maximum over lifts equals W(y)+p. The adversary chooses a lift for which every action satisfies the opposite inequality. Both are pure stationary policies and telescoping gives their respective bounds of pn/q±span(W)/q over n strips against arbitrary play by the other player. When used together equality holds at every strip. Their deterministic next-state map has a cycle of length at most K. Summing equality around that cycle makes its integer total cost equal to length times p/q, so q divides the cycle length and q≤K. There is no assumption that the whole normalized-array period itself is ≤K.

The larger precision test can use the existing [exact reverse-cycle sweep](../../04-computation/experiments/collatz_15_visible_cycle_scan_20261211.cpp). For any old payoff of span D, a valid starting gap exists within four, so all optimal gaps are ≤D+4; the sweep's D+4 warm-up costs no approximation. At every other position the sweep is the exact backward minimum along the positive-gap doubling cycle.
