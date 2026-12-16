# The integer information a Mondrian contraction must retain

The [weighted two-terminal contraction](https://github.com/eliottcassidy2000/math/blob/98605a7e42b3aef5274a7a4c1dbc364f6494d2db/research/mondrian-two-terminal-module-schur-and-area-jacobian.md) retains the exterior solve. Here is an exact interface for its omitted integer-grid test, and a joint bound stronger than the separate [factorial grid bound](https://github.com/eliottcassidy2000/math/blob/a21c7c1a1037dc289e9e5a1ee7ea64385a315d11/research/heraclitus_mondrian_series_parallel_congruence_and_factorial_denominator.md).

For a fixed embedded rectangular module, normalize its outer box to the unit square by independent positive scaling on both axes. If the normalized coordinates are rational, let d_x and d_y be the lcms of their reduced denominators on each axis. The complete grid condition for expanding this module in a box with integer origin, width W and height H is
```
d_x | W   and   d_y | H.
```
Necessity follows from each individual normalized coordinate; sufficiency follows by multiplying every coordinate. If some normalized coordinate is irrational, no positive integer box realizes that normalized geometry. This interface is exact for integer grid existence in literal rectangular boxes. It does not record prescribed contact restrictions, tile congruence with other modules, or the complexity of finding the module.

## Arithmetic of composition

For a stack of two fixed modules whose tile counts are m_1,m_2 and whose individual tiles all have the same area, put k=m_1+m_2. Their widths are the same; their height fractions are m_i/k. Both subboxes, including their endpoints, must be integer after scaling. Thus the combined type is exactly
```
d_x = lcm(d_(x,1), d_(x,2)),
d_y = lcm_i [k d_(y,i) / gcd(m_i, k d_(y,i))].
```
A side-by-side composition swaps x and y. The second expression includes the location of the dividing seam because every child denominator lcm includes the boundary coordinate 1. In p-valuations this is a max of child costs plus the signed valuation of k/m_i, clipped at zero. Exterior area on its own cannot determine it: a 2-by-2 array of equal-area cells has type (2,2), whereas four stacked strips of the same normalized total area have type (1,4).

## Both axes share one factorial budget

For **each individual** equal-area k-leaf slicing tree,
```
d_x d_y divides k!.
```
In particular it is not merely true that each denominator divides k! separately.

Induct on the tree and fix a prime p. Write v for v_p and choose a stack orientation. An x-valuation is v(d_(x,j)) for a maximizing child j. If the y-valuation is zero, the bound follows from the x child's induction bound. Otherwise choose i giving y-valuation v(d_(y,i))+v(k)−v(m_i). If i=j, induction bounds their sum by v(m_i!)+v(k)−v(m_i), at most v(k!) because k!/m_i! includes k. If i≠j, induction bounds the sum by v(m_i! m_j!)+v(k)−v(m_i). The remaining needed divisibility is exactly the integer identity
```
k! / (m_i! m_j!) = (k/m_i) binomial(k-1,m_i-1).
```
Horizontal composition is symmetric. The same proof works for positive integer leaf-area weights summing to k, using a weight in place of a leaf count. It does not apply to arbitrary nonslicing seams.

The budget is sharp as a universal divisibility statement: for each prime, the p-specific comb that splits the height at every count divisible by p reaches v_p(k!) on that axis alone. Some layouts genuinely spend the budget on both axes: three leaves formed by stacking a one-tile strip and a two-tile side-by-side strip give (d_x,d_y)=(2,3), whose product is 3!. The factorization is about primitive grid denominators, not an assertion that a perfect partition exists or that seam selection is polynomial.
