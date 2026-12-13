# The perpendicular Gilbreath staircase has an exact cancellation ledger

The user's orange upper band and red left edge suggest two genuinely different staircases. A forward unsigned-difference path asks whether a large seed can reach a cell. The **perpendicular inverse chart**, based on one fixed vertical trace, asks how much positive Pascal growth has been removed by the actual comparisons. Here is an exact identity and an unconditional consequence for consecutive primes. Neither asserts that the orange region avoids the red edge.

Start with the [comparison precision obstruction](https://github.com/eliottcassidy2000/math/commit/13b56928ffe2a0d6a1ac3cdddaf9809e5eb81158), the [higher-bit comparison ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/dcf542f6b82000ce88a8d0813ee696fdd332ae5c), and the [unit wall](https://github.com/eliottcassidy2000/math/commit/ad81ccdbc18760b2457c62b94c79399d94325ac2). A unit wall bounds propagation from the right. The result below needs no binary wall and does not give such a propagation bound.

## Exact inverse growth and its nonnegative charges

Let x_(t,j)≥0 and x_(t+1,j)=|x_(t,j+1)−x_(t,j)|. Choose a left column j=0 as base; any translated column is allowed. Write w_t=x_(t,0), let T shift time forward by one, and let b_(t,j)=1 when x_(t,j+1)<x_(t,j) and zero otherwise. Then the inverse step to the right is
```
x_(t,j+1) = x_(t,j) + x_(t+1,j) − 2 b_(t,j) x_(t+1,j).
```
Ties carry zero loss. Its all-plus envelope B_(t,j)=(1+T)^j w_t is not merely an upper bound: for any prescribed nonnegative wall w it is the **largest possible completion**, simultaneously at all cells, because B_(t,j+1)−B_(t,j)=B_(t+1,j). It is a valid difference array with that wall. The exact deficit is
```
B_(t,j) − x_(t,j)
  = 2 sum_(0≤k<j) sum_(0≤s≤j−1−k)
      binom(j−1−k,s) b_(t+s,k) x_(t+s+1,k).
```
Subtract the inverse step from the envelope recurrence and iterate. Every occupied comparison is charged once, with the number of routes from that mark to the target. All charges are nonnegative. This is a triangular region in inverse coordinates, opposite to the forward cone controlling the left red edge. Unlike independent sign relaxations, heights multiplying the signs are the actual local heights.

One can also expand the signed inverse recurrence directly: every length-j inverse path ending at wall time t+s carries weight w_(t+s), and its sign is the product of 1−2b on its diagonal moves. There are binom(j,s) such paths. Total absolute path weight is B_(t,j), and positive mass minus negative mass is x_(t,j). This signed path picture and the nonnegative charge ledger are distinct readouts: a single sign may change huge path mass but its charge is weighted by the actual height that reaches that sign.

## Real primes need unbounded-depth charges

Take the top tape to be half-gaps between successive odd primes (optionally subtract one from each at the initial row). For any fixed left column and fixed row t, B_(t,j) grows faster than every fixed power of j, whereas x_(t,j)=O_(t)(j²), with constants also allowed to depend on the initial column. Moreover, for every fixed row threshold H, the charges with comparison row ≤t+H account for an asymptotically zero fraction of B_(t,j). Thus asymptotically all of its mass is removed by genuinely unbounded-depth comparison charges. In the signed-path description, positive and negative path masses each tend to half the unsigned mass.

To prove the growth claim, the [prime number theorem](https://dlmf.nist.gov/27.2) gives p_n=O(n²), so every actual fixed-row cell in the stated range is bounded by the maximum of O(1) neighboring initial gaps, itself O(j²). The parity on a fixed column is not eventually zero. If it were zero from T0 onward, the inverse recurrence mod 2 would make the entire row at T0 and all later rows even, to the right of that column. Choose T0≥1 so the optional subtraction of one at the top has disappeared. If c_j=(p_j−1)/2 mod 2 encodes the odd-prime classes, the even-row assertion says (1+S)^(T0+1)c=0 on a whole tail. Raising the difference order to the next power of two makes c periodic there, contrary to [Shiu's arbitrarily long runs of both classes modulo four](https://doi.org/10.1112/S0024610799007863). Any sufficiently late nonzero wall entry w_(t+s)≥1 gives B_(t,j)≥binom(j,s), and s can be taken arbitrarily large. Thus B dominates every fixed power.

For a fixed H, the actual heights in the summands with s≤H are O_H((j+1)²). The hockey-stick identity sums the relevant binomial factors to binom(j,s+1) over k. These shallow charges are polynomial in j; divided by B they vanish. The total charge equals B−x and is asymptotic to B. Even if the left edge is ever proved binary, this conclusion shows that fixing only a bounded number of comparison rows cannot explain the opposite staircase. It does not quantify how the required depth scales with j, or bound the reach of the orange cells.

## What the two encodings keep

- **Tournament:** in an n-leaf finite forward cone, every comparison has an interval with two distinct extreme leaf addresses. Every unordered pair of endpoints occurs exactly once. Orient the corresponding labelled tournament edge by the comparison (mark ties separately or choose the positive convention). Thus a comparison array is a labelled tournament with interval addresses; the discharge cell in the perpendicular chart uses that same sign in the inverse shear. Forgetting labels, or retaining only the tournament isomorphism class, discards the weights and locations of the charges. Not all free tournaments are asserted realizable by actual integer comparisons.
- **Collatz:** each conditional inverse update is the integral shear (u,v)↦(u±v,v), with the choice of sign as its branch mark. This is an exact map in the Gilbreath coordinate system and an analogy to keeping the branch in an inverse Collatz step, not an identification of the two dynamics. Read with the [signed Collatz branch archive](https://github.com/eliottcassidy2000/math/commit/45ff711ee5d7d56293e26bb1de57bba7d7fe7c13).
- **Hard direction left over:** a large cancellation in the perpendicular chart does not give where the cancellations lie along the forward high-parent paths to the red wall. A proof of wall avoidance still has to connect those two marked readouts, or produce an actual binary right wall.
