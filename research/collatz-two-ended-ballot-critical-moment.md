# A two-ended prefix guard gives the critical Collatz entropy moment

In any translated interval of length X, a nonrepeating orbit of either signed shortcut rail visits at most
```
O(X^theta / (log(2X))^(3/2)),       theta=H_2(log_3 2).
```
This strengthens the [all-prefix charging and one-ended ballot estimate](https://github.com/eliottcassidy2000/math/blob/d9af825dfd457d668f53d02dcf04385a857ee253/research/collatz-all-prefix-entropy-occupancy-log-gain.md). It applies even to any forward-closed set on which the map is injective, including a primitive cycle. The change is to place the logarithmic guard at distance from the **nearer end** of the inspection window. In particular, the endpoint is charged at a constant threshold, rather than at the bottom of a logarithmic trough.

## Cohorts still cost a summable amount

Write alpha=log_3 2, k=floor(log_2 X) and W_t=o_t log 3-t log 2. Fix c>1/theta and large constant D. Charge a start at its first t<=k with
```
W_t <= -D - c log(1+min(t,k-t)).
```
If grouped by t and its exact odd count, its image interval has length at most
```
X e^(-D) (1+min(t,k-t))^(-c) 3^(-j) + O(X^gamma+1),
gamma=log_2(3/2),       j>=0.
```
The output slope is common within the cohort; all affine carries are bounded by (3/2)^t. Each cohort transfers injectively into its image interval; no claim of disjointness between images. For the inductive envelope phi(X)=X^theta/log(2X)^(3/2), the small cohorts with linear length <=X^rho for gamma<rho<1 cost O(k² phi(C X^rho))=o(phi(X)) times the induction constant. The others have comparable logarithmic factors and their cost is bounded by a constant times that induction constant times
```
phi(X) e^(-D theta) sum_(t=1..k) (1+min(t,k-t))^(-c theta)
                       * sum_(j>=0) 3^(-j theta).
```
The time sum is bounded by twice the corresponding infinite one-end sum, hence uniformly bounded. As before, choose D large and then the base interval threshold large, so all charges use at most half the induction bound.

## Moving logarithmic survival has no logarithmic loss

For any bounded, mean-zero, positive-variance increment law in this calculation, write V_t for the walk from zero. For c fixed, a>=0, we claim
```
Pr(V_t >= -a-c log(t+1) for all t<=n) <= C_c (a+1)/sqrt(n).
```
Let tau be the first crossing of that lower barrier. The fixed-barrier estimate from Hadamard's argument, applied to the deeper constant barrier up to time t, gives
```
Pr(tau>t) <= min(1,C(a+1+c log(t+1))/sqrt(t)).
```
In particular E[log(tau+1)^q] <= C_(c,q)(a+1) for q=1,2, by integrating the exponentially decaying log-scale tail; tau is almost surely finite.

For the improved estimate let sigma be the hitting time of the upper level sqrt(n). Stop at rho=min(tau,sigma,n). The crude bound is enough to control the overshoot: the negative part V_rho^- is at most a+B+c log(rho+1), where B bounds an increment. Since rho<=tau, the negative first and second moments are at most C_c(a+1) and C_c(a+1)^2. By mean zero at the bounded stop, E V_rho^+=E V_rho^-. A hit of the upper level before the lower one by n therefore has probability O_c((a+1)/sqrt(n)). Also V_rho^+<=sqrt(n)+B, so the increment-variance martingale gives
```
variance * E rho = E V_rho²
 <= C_c ((a+1)sqrt(n) + (a+1)^2).
```
If a>=sqrt(n) the desired claim is trivial. Otherwise this bounds the probability of not exiting before n by O_c((a+1)/sqrt(n)). Combining the two cases proves the moving-barrier bound, for either the walk or its reversed-sign increment law.

## Ballot at the near-end threshold

Tilt the parity steps to Bernoulli(alpha), so W is centered and a word ending at z has tilted mass 2^(-theta k) exp(lambda z), where lambda=log(alpha/(1-alpha))/log 3>0. An uncharged word ends at z>=-D. On the first third it survives a logarithmic barrier starting at -D, and on the reversed, negated last third it survives one starting at -D-z. The independent middle third has point masses O(k^(-1/2)). Conditioning on the two outer blocks thus bounds the tilted endpoint probability by
```
C_c (1+D)(1+D+z) k^(-3/2).
```
Unweight and sum over z>=-D, spaced by log 3. Because the lower endpoint threshold is now fixed, the weighted sum of (1+D+z) exp(-lambda z) is a constant independent of k. This yields O(2^(theta k) k^(-3/2)) uncharged words. Each occupies at most two starting sites in the height interval. Together with the contracted cohorts, this closes induction for phi.

## Critical moment and moving tables

By the [convergent signed table product](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md), the table height and bare multiplier A_j are comparable on any fixed nonrepeating orbit. The occupancy estimate now gives the *unweighted critical sum* sum_j A_j^(-theta)<infinity. Even a log weight (log(2+A_j))^q is allowed for q<1/2, by dyadic summation. In density one, A_j exceeds j^(1/theta)(log j)^u for any u<3/(2theta), about 1.579. Neither result excludes a genuinely escaping orbit.

The first-hitting endpoints used for charging are **not** assumed injective across different times. A companion [first-descent collision analysis](https://github.com/eliottcassidy2000/math/blob/a743fa4f69a4253f521ab34f3a477257a8fac39d/research/collatz-first-crossing-fibers-ladder-collision.md) exhibits square-root-size fibers on individual actual paths for the ordinary first crossing. The present proof only uses the fixed-time injection within each cohort.

Archive transfers: the [Frobenius precision comparison](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) suggests keeping the endpoint normalization separate from interior loss; [guarded Fibonacci products](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) motivate a guard at both ends of a movable block; [ternary Golay centroids](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) distinguish endpoint labels from the marked fibers that share them.
