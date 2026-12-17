# The typical Mondrian minimum fixes both arm sizes, not just the cost

Use the [typical Gaussian law](https://github.com/eliottcassidy2000/math/blob/c1a68bd6f6ff4d47d31eac8b984ec4f4157bab65/research/mondrian-two-panel-typical-dyadic-gaussian-law.md) and its good-address event. Put F=floor(N/2), q=floor(N/5), v=v₂(N), A=s₂(F), B=s₂(q), and let d be the minimum 2-adic exponent in the two-24-panel full-cut grammar. If a,b are the two arm sizes of **any** minimizer, their values satisfy
```
5d = N+2v−A−B+O(log k),
a,b = (2N−v−2A+3B)/5+O(log k).
```
This holds simultaneously for all minimizing trees, away from the same exceptional O(k⁻³) fraction of N in [2^k,2^(k+1)). In particular the arms of any two optimal trees differ by O(log k), even if their cut directions are different.

## Recover the two named arms

On the good event, the exact marked [spine ledger](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md) gives each arm swing as a−B+O(log k) or b−B+O(log k). The width valuation interval has length 2d−v. Therefore both a and b are at most U=2d−v+B+O(log k). The outer anchored estimate E_o+s₂(u)≤d+A+O(1) gives a+b≥N−d−A+B−O(log k). The first displayed formula for d makes this last lower bound equal to 2(2d−v+B)−O(log k). Neither arm can have a larger downward deviation, because the other cannot make up the missing budget. Substituting for d gives the claimed arm formula and fixes the outer length N−a−b as well.

The same proof applies to any square whose exponent differs from the minimum by at most a fixed multiple of log k, by absorbing its excess into the error. This is an allocation statement, not uniqueness of the tiling.

## Joint Gaussian at scale √k

For random N as above, write X=(A−k/2)/√k and Y=(B−k/2)/√k. The remainder-five transducer gives a joint Gaussian: for any real linear combination of the two centered transition rewards, the finite-state Poisson correction centers each row, and the same tilted-matrix proof applies. X has limiting variance 1/4 by the independent fair input bits. Y has limiting variance 1/4 as well: conditional on a uniformly chosen starting remainder and a block of k fair bits, the map sending the start remainder and input block to the quotient block and ending remainder is a bijection. It is exactly division of the uniform integer on [0,5·2^k) by 5. Thus the output block under that start is uniform; the asymptotic tilted eigenvalue and its derivatives are independent of the initial law. Finally the variance of X+Y is 3/5 by the one-reward calculation, so Cov(X,Y) tends to 1/20 in the limiting Gaussian covariance matrix.

Now set
```
D = (d−N/5+k/5)/√k,
J = (a−2N/5−k/10)/√k.
```
Since v/√k tends to zero in probability, the limiting pair is ((−X−Y)/5, (−2X+3Y)/5). Its variances are 3/125 and 53/500, with covariance −3/250. The other arm has the same limiting fluctuation J, not an independent copy. The centered and scaled outer spine length has limit −2J.

This sharpens the shared-clock perspective: the two linked digit counts determine not only the cost but the placement of the two arms. Forgetting the individual arms still predicts the cost, but treating their fluctuations as independent would give a wrong outer-length variance.
