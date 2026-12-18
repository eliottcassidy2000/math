# All three arithmetic budgets sharpen the integer-lag upper-edge fence

For the [integer-lag upper-edge problem](https://github.com/eliottcassidy2000/abstract-structures/blob/3518f02b7a5a01b264198b56f9c1dcd4ebb68f4c/abstract-concepts/narcissistic-upper-sieve-edge-integer-lag-height-cost.md), the constant 1/8 in the lower bound can be improved to **89/600** by charging both soft phases, not just the primes dividing the lag. In the notation of that note, as T→∞,
```
(89/600 − o(1))/[(log T)^2 log log T] ≤ d(T)
 ≤ (3/8 + o(1))/[(log T)^2 log log T].
```
The improved constant is sharp for the relaxation that retains only the three logarithmic budgets and disjointness of the phases. It is not shown sharp for actual t. No estimate of simultaneous quadratic prime values is used.

## Three nested cuts, not three independent tails

Write L=log T. At each allowed split prime p, the exact local factor is 1+(p W−16)/(p−2)^4. As in the [residual covariance calculation](https://github.com/eliottcassidy2000/math/blob/53c533d02614b5d957c0cafe8cd3ad522bfc4990/research/heraclitus-narcissistic-quadratic-residual-covariance-signs.md), W is 6,4,1,0 on the respective phases p|t, p|t²+1, p|t²+4 and all others. Ignore the finite excluded primes (enlarging that deletion only weakens the lower bound). The first three phases A,B,C are disjoint, since p>3. Their log-costs are bounded by L, 2L+O(1), 2L+O(1), by the sizes of the three respective nonzero integers for 1≤|t|≤T. Therefore the three nested sets S_1=A, S_2=A∪B, S_3=A∪B∪C have cumulative budgets L,3L,5L up to O(1).

The local weight decomposes exactly:
```
6−W = 2·1_(p notin S_1) + 3·1_(p notin S_2) + 1_(p notin S_3).
```
For any fixed η>0 and sufficiently large p, the logarithmic deficit at p is at least (1−η)(6−W)/p³, by taking the log ratio of the two positive local factors or integrating its derivative in W. Small primes have nonnegative deficits and can be ignored for a lower bound.

For a set of cost at most cL+O(1), the cheapest-prime prefix with cutoff Y=(2c+ε)L has cost exceeding that bound for large T. This prefix removes the most sum of p^(-3) among all sets of cost no larger than its own: compare the missing prefix cost to the added post-prefix cost, and use that p^(-3)/log p decreases in p. The remaining split-prime mass is thus asymptotically at least 1/[4(2c+ε)^2 L² log L], using the fixed-progression prime number theorem. Apply this separately to c=1,3,5 in the exact decomposition. Let η,ε decrease to zero:
```
2/(4·2²) + 3/(4·6²) + 1/(4·10²)
= 1/8 + 1/48 + 1/400
= 89/600.
```
The old 1/8 retained only the first of these three costs. The unchanged upper bound is given by the split primorial in the source result.

## Relaxation sharpness and an arithmetic rigidity test

In the relaxed problem, assign A the initial split-prime interval up to (2−ε)L, B the next interval up to (6−2ε)L, and C the next up to (10−3ε)L. Each phase's separate log-cost meets its own budget for large T. The three residual tails then attain the constant on letting ε decrease. This is a combinatorial assignment, not a choice of an integer lag t.

Conversely, if actual lags asymptotically attain this lower constant, then for every fixed ε>0 their three nested memberships must approximate the three initial prime intervals, outside a relative ε-band around each cutoff, in logarithmic mass o(L). To see this for one budget cL, compare the actual set to the prefix at Y=2cL. Write λ=Y^(-3)/log Y. Relative to λ, each omitted split prime below (1−ε)Y costs strictly more by a fixed fraction, and each added prime above (1+ε)Y recovers strictly less by a fixed fraction. Consequently the gain gap between the two sets is at least a positive ε-dependent constant times λ times their far symmetric-difference log-mass, minus o(λL) from the difference of budgets. Since each of the three coefficients in the decomposition is positive, equality in the summed leading bound forces equality at each tail, hence the asserted o(L). In particular merely approximating the split primorial inside t does not show relaxation sharpness: the two *neighboring quadratic values* must simultaneously carry almost the full prescribed annuli.

The [CRT rare-band law](https://github.com/eliottcassidy2000/abstract-structures/blob/6b4228ce442cc7f931e19f271c70ee179fd2c592/abstract-concepts/narcissistic-residual-sieve-upper-edge-small-window-law.md) permits independent phases; the actual lag requires these shared size budgets. The [moving prime-shift singular-series threshold](https://github.com/eliottcassidy2000/math/blob/a25c77b424784904239e9d234599cb801bc18f35/research/parallel-prime-shift-local-singular-series-uniform-threshold.md) supplies a related prime-cost comparison but for a different objective. And the [archived 89 centroid count](https://github.com/eliottcassidy2000/math/blob/27a920028e282319d361c7b7f48e53b1f5f6c54f/05-knowledge/results/littlewood_golay_centroid_stabilizer_and_paley_tetrahedral_seams_20261212.md) coincides with the numerator here for unrelated reasons: 2047/23 in Golay versus the sum of three distinct cutoff weights above.
