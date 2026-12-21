# A relative mark law for the first frozen Pell hit

This answers the unbounded-weight test raised in [Hardy's critical moment note](./hardy-erdos367-pell-menu-critical-moment-window.md), in the stationary frozen-ratio phase model used by [Shannon](./shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md). It does not rely merely on convergence of the total hit count.

Let T be doubling on the Lebesgue circle. Let A be a union of at most M intervals of measure p, with no return at lags 1 through m. Write tau for the first hit in times 0,1,... . For **every nonnegative integrable** mark g on A, write mu_g=(1/p) integral_A g. For every n,
```
| E[g(T^tau x) 1_{tau<n}] - mu_g P(tau<n) |
   <= 2 n p mu_g (m p + 4 M 2^(-m)).
```
In particular on the Poisson time scale n=floor(t/p), the relative moment error tends to zero as soon as m p + M 2^(-m) tends to zero and the hit probability has a positive limit. There is no factor ||g||_infinity. The mark and its order can change with the target.

## Proof: condition on the exact present phase

Fix time j. Conditional on T^j x=u, its preceding j binary symbols are fair. For a lag k>m and k<=j, approximate the old event T^(j-k)x in A by membership in the length-2^(-k) dyadic cells wholly inside A. This approximate test is a function only of the preceding j bits, so the entire joint ledger of such old tests has a law independent of u. At most 4M dyadic k-cells touch interval endpoints. The conditional probability of a disagreement at lag k is at most 4M 2^(-k), uniformly in u, since exactly one point with prescribed tail u sits in each k-cell with probability 2^(-k). Sum over all k>m to get 4M 2^(-m). The same bound covers unconditional disagreements.

If u is in A, no earlier hit at lag <=m is possible. Without the conditioning, ignoring these recent lags costs at most mp. Thus uniformly for almost every u in A the conditional probability of no previous hit differs from the unconditional probability by at most mp+8M 2^(-m). One can avoid the factor two on the old error by instead comparing both the weighted and unweighted current-hit probabilities directly to the *same* phase-independent dyadic ledger: each costs at most 4M 2^(-m), and both ignore recent lags exactly. Multiplying by g and integrating produces time-j error at most 8M 2^(-m) p mu_g, already stronger than the displayed bound. Sum over j<n. No bound on pointwise mark values was used.

## Pell scaling and divergent moments

With ratio frozen at a fixed positive value, the marked Pell phase set is within O(C/H) of 7/10, where C is the size of the allocation sweep and H is the CRT spacing. There are no returns up to m=log_2(H/C)+O(1), by the 7/10 nonreturn. On the reciprocal-power menu, the radius-1/8 intervals merge into one core plus O_beta(C^(1/(1+beta))) isolated components. Thus epsilon=mp+M 2^(-m) is exponentially small in valuation depth (C is linear in e and H grows exponentially).

Take g to be the p-th power of the nonnegative normalized target coordinate, allowing the moment order to move in Hardy's 1/log C window. At each fixed positive Poisson horizon, conditional on a hit before the horizon, its **first** mark has moment mu_g times 1+O_t(epsilon). This transfers the divergent wing moments and the order-one critical crossover constants to the first hit in the frozen phase model, since the geometric moments grow at most polynomially in C on a compact range of moment orders. It does not transfer them to a fixed, non-frozen arithmetic ratio, or give an upper bound for Erdős #367.

Three archive moves combine here: [Ferrers ranks](https://github.com/eliottcassidy2000/math/blob/cf3b2a02a8c1ebea6b65ef7618807b2ad57a7706/research/rule30-rank-ferrers.md) remove a bounded prefix of the state space rather than averaging it away; [the atlas comparison-algebra card](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) retains a missing mark only in the chart that reads it; and [the fixed-wheel example](https://github.com/eliottcassidy2000/math/commit/40e6a53a4a4b1e29c0540e5e786c0e4c0dd964e7) warns against transferring a uniform phase result to one fixed arithmetic address.
