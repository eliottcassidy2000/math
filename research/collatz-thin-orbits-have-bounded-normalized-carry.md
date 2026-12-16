# Thin Collatz orbits have bounded total normalized carry

The [uniform thin-orbit estimate](https://github.com/eliottcassidy2000/math/blob/7b38a14cd16502c890e604edbd7fc6f373cb99cd/research/collatz-thin-orbit-logarithmic-ballot-improvement.md) gives a stronger drift conclusion if applied **before** replacing the additive carry by a linear-in-time bound. The estimate is an input here.

Write x_j=T^j(n), A_j=3^(number of odd steps before j)/2^j and z_j=x_j/A_j. On even steps z is unchanged. On each odd step, exactly,
```
z_(j+1)/z_j = 1 + 1/(3 x_j).
```
On a segment with distinct vertices the sum of reciprocals of its heights is absolutely bounded, uniformly in the segment and seed. Indeed, write H=H₂(log₃2)=0.949955527…<1 and let b=κ/H−3/2 be the logarithmic exponent in the linked estimate. Occupancy in [2^h,2^(h+1)) is O(2^(hH)(h+1)^b log(h+2)). After multiplication by 2^(-h), the resulting series converges. Multiplying the displayed one-step factors and using log(1+t)≤t gives
```
n ≤ z_j ≤ Cn
```
for an absolute C on every nonrepeating segment starting at n. On an infinite nonrepeating orbit, z_j increases to a finite limit z_∞. The contribution to log(z_∞/n) from all vertices at least X is O(X^(H−1)(log X)^b log log X) by the same dyadic sum.

## Stronger necessary record drift

Write M_N=max_{j≤N} log₂ A_j. The first N+1 distinct points lie below Cn·2^M_N, with **no factor N**. Applying the linked estimate at that height yields
```
M_N ≥ (log₂ N)/H − (b/H) log₂ log N
      − (1/H) log₂ log log N − O_n(1).
```
For horizons with M_N>2 log₂N the claim is immediate; otherwise the occupancy inequality first gives M_N bounded below by a positive constant times log N, making the iterated logarithms interchangeable up to bounded terms. The leading coefficient is 1/H=1.0526808586…, rather than 1/H−1. It holds for any infinite nonrepeating positive orbit, not just a coefficient survivor. Also A_j tends to infinity along any escaping orbit, because x_j tends to infinity and z_j stays bounded. These bounds do not rule out faster growth.

The [directed boundary-circle test](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md) identifies a marked escape; the [chain-recurrence classification](https://github.com/eliottcassidy2000/math/blob/1834f728061919abad3f3b9204eca233f203d28e/research/collatz-chain-recurrence-detects-exactly-the-escaping-seeds.md) distinguishes it from a finite cycle. Here the arithmetic occupancy theorem gives a quantitative condition on the same marked trajectory, with no appeal to an exotic smoothing.
