# Prime deficits in a random deck lift are positively dependent

This is a dependence result extracted from [Hardy’s exact seam-fiber period census](https://github.com/eliottcassidy2000/math/blob/3e8c20b714697532ac5d2d728b82c84404489b7e/research/hardy-riesel-deck-seam-lift-period-distribution.md). The product formula for the 45-clock’s full-period probability is special to clocks with two distinct primes. From three primes on, the maximal prime deficits are strictly positively correlated, even after fixing the seam.

Fix an odd clock d and a seam value, and pick a lift uniformly in its fiber. Let F(k) be the probability its period divides k, for k|d. Then
```
F(gcd(k,l)) F(lcm(k,l)) ≥ F(k) F(l).
```
If either term on the right is zero this is immediate. Otherwise both strides are admissible, so their meet and join are too. Use Hardy’s p-primary count. The log at prime p, up to a constant independent of k, is
```
2 log(p) [ gcd(m,k) J_p(k) − min(a, v_p(k)+1) ],
m=d/p^a,  J_p(k)=Σ_(j=0)^(a−1) p^min(j,v_p(k)).
```
The last term depends on one coordinate and cancels in the lattice difference. The first is a product of positive nondecreasing functions of the individual valuations of k. To check the inequality for any such product, factor out its value at gcd(k,l). The remaining values at k and l are A and B with A,B≥1 (disjoint sets of increased coordinates); at lcm they are AB. The lattice difference is (A−1)(B−1)≥0. This proves the log-supermodularity inequality. For two bounded-period events on disjoint prime coordinate sets, their join is the unrestricted stride d, so it gives positive quadrant dependence.

## The full-rung failures

For distinct primes ℓ,r dividing d, let F_ℓ denote the event that the period divides d/ℓ, i.e. the top ℓ-digit fails. All squarefree stride reductions admit every seam value. The exact excess over independence is
```
Pr(F_ℓ ∩ F_r) / (Pr(F_ℓ) Pr(F_r))
 = ∏_(p^a||d, p≠ℓ,r)
      p^[2 (d/p^a) (1−1/ℓ) (1−1/r) (1+p+⋯+p^(a−1))].
```
At p=ℓ or r its own top stride reduction is invisible to the p-power block (the action there already has order p^(a−1)); the log difference vanishes. At any other p the stride cuts the number of prime-to-p cycles by 1/ℓ, 1/r or their product, which gives the stated expression. Thus with exactly two distinct primes the two top failures are independent, as at 45. With at least three distinct primes, every distinct pair of top failures is strictly positively correlated. At 105 the failures of 3 and 5 occur jointly with probability **7^16 times** their independent prediction, uniformly in the seam. The probabilities are individually small; the factor describes the relative, not absolute, enhancement.
