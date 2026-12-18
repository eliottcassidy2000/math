# Nearby Armstrong wheel records share one reciprocal-prime budget

The [single-shift height record](https://github.com/eliottcassidy2000/math/blob/5f91e665cd14b09f7fe6abbdd986a50356a6805e/research/armstrong-wheel-height-records-prime-budget.md) and [random Euler law](https://github.com/eliottcassidy2000/math/blob/568b9cb65602d88d74a83d6aa2a77902ab63487c/research/armstrong-fixed-shift-wheel-random-euler-law.md) fix one shift at a time. Several nearby, distinct shift labels have a sharp joint record region: a cross-polytope, not the Cartesian product of the one-shift record intervals.

Let Z(s) be the log of the plus/minus orientation ratio of the all-prime candidate wheel, for positive s≡0 mod 6. Fix distinct integer offsets g_1,...,g_k all divisible by 6, and form the finite set of vectors
```
(Z(h+g_1),...,Z(h+g_k)) / log log log H,
      h≡0 mod 6,  0<h≤H,  h+g_i>2 for all i.
```
As H→infinity these sets converge in Hausdorff distance to the unit l¹ ball in R^k. In particular, for any prescribed signs σ_i,
```
max_h min_i σ_i Z(h+g_i) = (1/k) log log log H + O_g(1).
```
The difference from k independent records is a factor k. This concerns local Euler products, not simultaneous primality or the signed Hardy–Littlewood triangle deficit.

## One large prime can spend its collision only once

The [local-factor calculation](https://github.com/eliottcassidy2000/math/blob/dfd6b019a1d1faf88617d4fb7b1d3e735888ee02/research/armstrong-third-shift-crt-orientation-reversal.md) gives a log contribution +1/p+O(p^-2) at s≡2 and −1/p+O(p^-2) at s≡−2, and O(p^-2) elsewhere, uniformly over residues at large primes. Thus coordinate i has its two distinguished classes at h≡±2−g_i mod p. The 2k integer labels are distinct: equality across opposite signs would force some g_i−g_j=±4, impossible for multiples of six. For primes above a fixed bound depending on the offsets, their reductions are still distinct, so at most one coordinate can have a collision.

Put y=log H. The sum over coordinates of the absolute log contributions from primes ≤y is at most log log y+O_g(1), by Mertens and summability of the errors. For p>y the collision primes divide the nonzero integer
```
product_i [(h+g_i-2)(h+g_i+2)],
```
of log size O_g(log H). There are at most O_g(log H/log y) such divisors, and their reciprocal sum is O_g(1/log log H). Noncollision contributions have summable tails. This gives uniform containment in the l¹ ball up to O_g(1/log log log H).

## Realizing any point of the ball

Fix z with sum_i |z_i|≤1. Take a small fixed c>0 and y=c log H. The CRT modulus of primes through y, including the base class mod 6, is ≤H^(1/2) for large H. Among the sufficiently large primes ≤y, partition reciprocal-prime weight into k bins with target proportions |z_i| of its total, leaving a spare bin for unused weight. Greedy thresholding the ordered list hits every quota to O_g(1): a crossing can overshoot by at most one term, and there are only k quotas. On the i-th bin impose h≡2 sign(z_i)−g_i. On the unused bin select any class avoiding all 2k collision residues. Fix the finitely many omitted primes arbitrarily subject to h divisible by six. CRT admits h in [H/2,H], where every shift is positive for large H. The already used primes contribute z_i log log log H+O_g(1) in each coordinate, since log log(c log H)=log log log H+o(1). As above, the primes beyond y contribute O_g(1/log log H) uniformly. The construction has bounded error uniformly over the target z, proving Hausdorff convergence and the max-min formula.

## Interpretation

A large prime acts as a named witness, with the same mutual-exclusion feature as the [primitive-lift matching](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fc047cc1feb6cb32b12b418b926b4d905f2ebb6/sources/marked-dyadic-primitive-lift-uniform-moderate-deviations.md), but here the resource is reciprocal-prime weight rather than cell count. Free CRT bits for distinct prime packets can fill a cube; here nearby labels that compete for the *same* prime produce an l¹ budget. The proof depends on the precise signed collision addresses, not just on the count of forbidden residues.
