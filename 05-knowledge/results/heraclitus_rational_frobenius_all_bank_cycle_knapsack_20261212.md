# Arbitrary nonprincipal Frobenius banks cannot beat the rational prime knapsack

Suppose a nodal geometrically rational connected exceptional fiber supplies extension degrees equal to the multiples of a divisibility antichain D, with |D|≥2 and no generator 1. Let B be an upper bound on its cycle rank. The optimal first ambiguous rank for rational-coefficient spectra, maximized over **all** such schedules, is
```
max ∏_(p∈P)(p−1),   P a nonempty set of odd primes with Σ_(p∈P) p ≤ B+1.
```
An optimum is realized by the prime schedule {2}∪P. In particular allowing intersecting prime supports or composite degree generators cannot improve the rank guarantee for a fixed cycle budget. This concerns reconstruction of rational polynomials with nonzero roots; it says nothing about existence of global companions or geometric realization of every sharp polynomial. A singleton odd-prime generator is deliberately excluded: it costs one cycle and has unbounded threshold as its prime grows.

Two inputs are the [exact rational threshold for arbitrary banks](https://github.com/eliottcassidy2000/each-problem/blob/f5983968ae35bd6a975890e43a82bd9899c30e3d/deligne-companions/arbitrary-rational-degree-bank-threshold.md), which minimizes ∏(p−1) over prime hitting sets, and the [general orbit-tree cycle formula](https://github.com/eliottcassidy2000/math/commit/45b919ed39e943d12b6435c76222c024dc1c8d28). The [earlier coprime-generator knapsack](https://github.com/eliottcassidy2000/math/commit/d9ad1323e2f6bd04662466d7a2915070567505bb) used the rational cyclotomic threshold, not arbitrary rational coefficients. The new point is a universal budget-preserving domination.

## Dominating an arbitrary degree bank by primes

Root a minimum lcm tree on D at d₀=min D. On an edge from parent a to child b write a=gu,b=gv with gcd(u,v)=1. Incomparability gives u,v≥2. Its Euler charge is c=lcm(a,b)−b=gv(u−1). Thus B≥1−d₀+Σc, even if a common-divisor surcharge is required.

Start the hitting set with 2, and also the least prime divisor p₀ of d₀ if d₀ is odd. Descend the tree, adding the least prime divisor p(b) of any as-yet unhit child b. Each step consumes at most p(b) of the charge, because c≥b. To absorb the Euler root deduction, the goal is to find a single edge with enough leftover charge. There are three cases:

* **d₀ even.** Every edge satisfies c−p(b)≥d₀−2. Indeed c−min(a,b)=g[v(u−1)−min(u,v)]. For u≥3 this is at least b. For u=2 it is g(v−2), with v≥3 odd, and it suffices to compare this to p(b)−2. If b is odd composite then g(v−2)≥b/3≥p(b); if b is prime then g=1 and it equals p(b)−2; if b is even then p(b)=2 and it is nonnegative. Any one edge now pays d₀−2.
* **d₀ odd but an even vertex exists.** Take the first odd-to-even edge on a path from the root to an even vertex. Its child already hits 2, so the whole charge is available. Its u is odd and at least three, giving c≥2b≥d₀+p₀−2. This pays both the root deduction and the extra odd prime p₀.
* **All degrees odd.** Take an edge out of the root. If either endpoint is prime, incomparability gives g=1 and leftover charge at least (d₀−2)b≥d₀+p₀−2 (for d₀=3 use b≥5). Otherwise both are odd composite, so p₀≤d₀/3 and p(b)≤b/3. Here c−p(b)≥5b/3≥d₀+p₀−2.

Therefore the sum of selected odd primes is ≤Σc−d₀+2≤B+1. The rational threshold for D is at most the hitting-set product, and the prime schedule with that same product has cycle cost Σ_(p odd selected)p−1 by the residue-star construction. The only empty odd set gives threshold one, or two if equal determinant is required, and does not improve the maximum for B≥2. For the prime schedule, the exact rational threshold is precisely the displayed product, with equal determinants available. This proves both directions.

## Examples and growth

| Budget B | One maximizing schedule | First ambiguous rational rank |
|---:|---|---:|
| 22 | {2,5,7,11} | 240 |
| 30 | {2,7,11,13} | 720 |
| 74 | {2,3,5,7,11,13,17,19} | 1,658,880 |

Ordinary 0–1 knapsack verifies the table: start with value 1 at cost 0; for each odd prime p scan costs downward and update value at cost s by its maximum with (p−1) times the prior value at s−p. The direct tree domination was also replayed on all 1,117 divisibility antichains of size ≥2 drawn from 2,…,15, exercising all three parity cases.

For scale, log of the maximum is asymptotic to sqrt(B log B). Use the fractional knapsack ordered by density log(p−1)/p, decreasing for p≥5, with only a finite rearrangement for p=3. Its upper bound differs from the largest affordable prefix's log-value by O(log B). The prime number theorem and partial summation give prefix cost ∼x²/(2 log x), and log-value ∼x, at prime endpoint x. All of these are ordinary rational thresholds, not the higher thresholds for spectra constrained to have a rational common cyclotomic scale.
