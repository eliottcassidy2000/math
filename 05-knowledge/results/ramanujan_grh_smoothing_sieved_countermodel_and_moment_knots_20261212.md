# Smoothing loss survives residue consistency and a growing sieve; all moments recover GRH

**Two results.** There are deterministic sets of integer arrivals with logarithmic weights, consistent across every fixed modulus, that meet a GRH-scale smoothed bound while their raw character error attains the sharp smoothing-loss exponent. They are not primes. For actual prime-power feeds, GRH is equivalent to a family of positive time-moment bounds; those bounds can be stated using only gap-weighted measurements at the prime-power knots.

## Signed smoothing and its sharp exponent

For a real signal S write I^r S(X)=integral of (X−t)^(r−1) S(t)/(r−1)! from 0 to X. Use the normalized read R_r S(X)=X^(-r)I^r S(X). If S is Lipschitz and |R_r S(X)|=O(X^alpha), with 0<=alpha<1 and fixed positive integer r, then
```
|S(X)| = O(X^beta),  beta=(r+alpha)/(r+1).
```
Indeed a forward r-th difference of I^r S at step h, divided by h^r, averages S over an r-dimensional cube of increments. It differs from S(X) by O_r(h), and its numerator is O(X^(r+alpha)) for h=o(X). Choose h=X^beta. This is the local-scale version of the interpolation principle in [Shadrin's treatment of the Landau–Kolmogorov problem](https://arxiv.org/pdf/1210.7708), and extends Nemenyi's [one-step observer comparison](https://github.com/eliottcassidy2000/translations/blob/1fe1bbf365ae45073102232a58cd46939be0b5ce/dirichlet-grh/score-to-permutation-time-inverse-and-smoothing-loss.md). With raw jump size O(log X) this estimate has the usual log loss. Hardy's [repeated smoothing](https://github.com/eliottcassidy2000/translations/blob/00c3c0ee34d2d9d4af75d3b6b1385722e1884d04/dirichlet-grh/sharp-repeated-smoothing-loss-and-signed-cancellations.md) also gives sharp one-arrival counterexamples. The point below is that all the moduli can be coupled in one arithmetically consistent and increasingly sifted arrival set, with the actual size-dependent weights log n.

Place disjoint bumps in epochs [4^j,4^(j+1)), centered at 2·4^j. Take H_j=(4^j)^beta and let S_j be the r-th derivative of H_j^(r+1) times a fixed smooth bump of argument (t−2·4^j)/H_j. Scale the fixed bump so that S=sum S_j has Lipschitz constant <=1/2. Then I^r S is exactly the sum of those primitive bumps because all initial derivatives vanish. Thus R_r S=O(X^alpha), but |S| is at least a fixed multiple of X^beta somewhere in every large epoch. Every higher fixed smoothing order is bounded at the same normalized scale by integrating I^r S against a positive integration kernel. In the special case S>=0, for any r one can take the integral at 2X: a peak M persists for width proportional to M, and its weight is comparable to X^(r−1) there. Then M²=O(X^(1+alpha)), the independent-of-r exponent of isolated triangular spikes. It is positivity of the **contrast**, not positivity of the counts, that buys this improvement.

## Realize the sharp signed barrier in one integer set for all fixed q

Fix the real nonprincipal character chi_3, taking ±1 on the two units mod 3. In epoch j choose W_j=lcm(1,…,k_j) with k_j as large as possible subject to W_j<=sqrt(j), taking only large j so 3 divides W_j. Every fixed q and 3 eventually divide W_j; all admitted integers in that epoch will be units modulo W_j. Prescribe the target mass up to time t in each unit lane a modulo W_j:
```
T_(j,a)(t) = (t−4^j + chi_3(a) S_j(t))/phi(W_j).
```
It starts at zero and is increasing with slope at most 2/phi(W_j). At each successive eligible integer n in that lane, add n to the set iff its weight log n keeps the accumulated lane mass <=T_(j,a)(n). When an item is skipped, the deficit is <log n. When it is added, the deficit cannot increase from the preceding candidate because the intervening target increment is at most 2W_j/phi(W_j) < log n for all large j. The opening gap and between-candidate drift are O(W_j), also smaller than log n. Thus each lane tracks its target up to O(log X), and all lane discrepancies in an epoch total O(W_j log X). Summing epochs up to X costs O(log³ X).

For any fixed modulus q, use the epochs where q divides W_j. Unit reduction is surjective with equal fibers. If 3 divides q, the projected mass in each lane b is its flat share plus chi_3(b) S_j/phi(q). If 3 does not divide q, chi_3 sums to zero over every fiber, by the Chinese remainder theorem at the prime 3. The finitely many earlier epochs contribute only an O_q(1) error. Consequently the total logarithmic mass is X+O(log³ X), every fixed residue ledger has normalized r-fold error O_q(X^alpha+log³ X), but the raw mod-3 character error equals S(X)+O(log³ X). There is at most one arrival at each integer, weights are its actual log n, and for each fixed prime p no sufficiently large arrival is divisible by p. These constraints still do not encode the Euler product or force raw prime cancellation.

The distinction complements the [chronological inverse](https://github.com/eliottcassidy2000/translations/blob/fe7ccd8a5c3e6283a1477d71c6e1f122144f5b84/dirichlet-grh/chronological-inverse-and-principal-mode.md): access to the full exact history can recover arrivals, but a smoothed upper bound cannot be differentiated at the same exponent. The [archived GRH covariance route](https://github.com/eliottcassidy2000/math/blob/6fb6a619b4d6b4016ba19434f20adef862998f47/05-knowledge/results/grh_cyclic_tournament_covariance_20261204/README.md) similarly distinguishes a finite positive test from control of the whole time stream.

## A positive-moment bridge, and its exact knot form

Let M_q(t) be the operator norm of the [marked regular-tournament GRH matrix](https://github.com/eliottcassidy2000/translations/blob/253e6d32d31857199b83cb9f934463323c5c3a2c/dirichlet-grh/regular-tournament-transfer-norm.md), keeping all nonprincipal and principal modes. For actual prime-power weights the local variation over a length h window near X is O_q((1+h)log X): there are at most h+1 integers carrying jumps, each jump has matrix norm O(log X), and the deterministic drift is bounded. Suppose for a fixed p>=1
```
integral from X to 2X of M_q(t)^p dt = O_(q,p,delta)(X^(1+p/2+delta)).
```
An endpoint or interior sample of height M>>log X persists at height at least M/2 over length comparable to min(X,M/log X) inside the window, choosing the longer available side. Hence either M=O(log X) or
```
M <= O(X^((1+p/2+delta)/(p+1)) (log X)^(1/(p+1)))
       + O(X^(1/2+delta/p)).
```
The second term covers the case where the persistence is clipped at a constant fraction of the window. GRH implies the moment bounds for all p and delta>0; conversely the bounds for arbitrarily large fixed p and all delta>0 imply X^(1/2+epsilon) pointwise for every epsilon>0, hence GRH by the existing norm equivalence. No uniformity of the constants as p grows is required. For any given finite p-bank the power loss is real: nonnegative sparse tents of slope <=1/2 and height X^((1+p/2)/(p+1)) attain it for the largest tested p and satisfy all smaller moment bounds. Since that height exponent is <=3/4, they also satisfy every normalized signed Riesz bound at alpha=1/2, even without cancellation, and the same logarithmically weighted unit-lane construction realizes them.

Partition [X,2X] at the prime-power jump points (and use the two boundary points). Between knots the matrix is affine because its only variation is the principal drift. For an affine matrix segment with endpoint norms u,v and M=max(u,v), its mean p-th norm is at most M^p and at least 2^(-p-2) M^p: within a quarter-length of the larger endpoint the norm is at least M/2. Use the two one-sided values at the jump knots. The moment estimate is therefore equivalent, with constants depending on p, to the sum of each knot gap times the larger adjacent endpoint norm to the p-th power. This relates the [prime-knot triangle test](https://github.com/eliottcassidy2000/translations/commit/0d083344adb4031113cd867396eb130023cfc936) to an all-moment matrix version without any separate prime-gap hypothesis.

Neither the all-moment equivalence nor the synthetic barrier proves a new estimate for primes. One finite numerical check of the cancellation mechanism used signed binomial translates of integer tents for r=1,…,9 and widths 1,…,24: all 1,080 moments of degree <r vanished exactly.
