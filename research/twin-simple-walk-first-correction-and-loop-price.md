# One- and two-term degree memory for the simple tournament flip walk

Let t=cn+tau be an integer, with fixed c≥0 and bounded tau, and consider the stationary ordinary simple unlabeled tournament flip walk. The same formulas hold after converse folding. Write M=binom(n,2), k=n−2. Using the [rare one-twin ledger and walk coupling](https://github.com/eliottcassidy2000/each-problem/commit/63cb5f1da7185af9d16a3233d43b47244cb18139), the degree autocorrelation at this lag is
```
e^(−4c) [1 + A/n + (B + A^2/2 − 8c)/n^2 + o(n^−2)],
A = 8c^2 − 4c − 4tau,
B = 64c^2 + (16c−4)tau − (28/3)c.
```
The physical walk has the same expansion with the −8c term omitted. The simple graph's rejected loop therefore has a second-order price only, even though an arc-by-arc coupling can reject with probability of order 1/n. For a floor lag take tau=floor(cn)−cn.

## Accepted physical walk for the named twin

For the named-pair discrepancy vector, each of k bits is toggled with probability 2/M in the physical walk P. At zero, the one within-pair arc is a loop of the quotient and is rejected in the simple walk. Removing precisely this arc gives the comparison discrepancy kernel P_star: it coincides with P away from zero, while at zero its row is P(0,.)+(P(0,.)−delta_0)/(M−1). The total variation between the zero rows is 2k/[M(M−1)]=O(n^−3), so there is no first-order change over O(n) steps.

The exceptional configurations and different-twin replacements in the cited ledger have normalized contribution O(poly(n)2^(−n)). Suppressing the marked loop does not spoil those estimates: on paths of t≤Cn steps, the accepted physical arc law has density at most (M/(M−1))^t relative to the physical arc law, with rejected words simply removed. Before any different twin or exceptional board the accepted arc model projects exactly to the simple vertices, because permitted nonloop flips have distinct targets. Condition the initial stationary degree-defect event on the one named twin as in the ledger. Dividing by its rare-event mass leaves exponentially small errors, so normalized degree autocovariance equals P_star^t(0,0) up to exponentially small error. The same reasoning applies after converse folding by its near-converse exceptional bound.

## Expansion of the physical return

Let J be binomial(k,1/2), alpha=4/M, theta=t alpha. The [physical Walsh clock](https://github.com/eliottcassidy2000/each-problem/commit/63cb5f1da7185af9d16a3233d43b47244cb18139) gives R(t)=E(1−alpha J)^t. Tilt the binomial by exp(−theta J); its new parameter is (1+e^theta)^−1. Its normalizing log factor is k(−theta/2+theta²/8)+O(n^−3). In the exponent the next two terms are −aJ²−bJ³, with a=t alpha²/2, b=t alpha³/3; subsequent terms uniformly total O(n^−3). Under the tilt,
```
E J² = n²/4 + n(−3/4−2c) + O(1),
E J³ = n³/8 + O(n²).
```
The variance of aJ²+bJ³ is O(n^−3), by the binomial moment bounds (or its Lipschitz constant O(n^−2) and Var J=O(n)), so the log of its exponential expectation differs from its mean by O(n^−3). This yields log R(t)=−4c+A/n+B/n²+O(n^−3).

## The isolated loop price

Put R_star(s)=P_star^s(0,0). Telescoping powers of the rank-one row perturbation gives the exact identity
```
R_star(t)−R(t) = (M−1)^−1 Σ_(s=0..t−1)
  R_star(s) [R(t−s)−R(t−s−1)].
```
Uniformly on l≤Cn the Walsh expression gives R(l)=exp(−4l/n)+o(1) and n[R(l+1)−R(l)]=−4 exp(−4l/n)+o(1), since alpha J scales as 4/n in probability and stays uniformly bounded after that rescaling. The direct row-distance comparison gives the same first limit for R_star. Summing yields R_star(t)−R(t)=−8c e^(−4c)/n²+o(n^−2).

Numerical birth-death replay for c=1 at n=50,100,200,400,800 gives scaled loop prices n²(R_star−R)/e^−4 approximately −8.611,−8.285,−8.138,−8.068,−8.034, tending to −8. These are diagnostics, not the proof. This expansion is for O(n) lags and not a global mixing-time estimate.