# Exact exponential rate of the largest anonymous flag fiber

The [one-state queue](https://github.com/eliottcassidy2000/math/blob/0d5a088ec996390a844c504eaa6b10707145788f/research/project11-anonymous-flag-max-fibre-dynamic-program.md) computes the maximum census fiber M_n at slope one, and [Euler's tripled construction](https://github.com/eliottcassidy2000/math/blob/a8084eb22eced4d67635869ea7b7910f888c7e75/research/euler-project11-uniform-tripled-census-fibre.md) optimizes constant multiplicity. The unrestricted rate is higher and has an exact one-dimensional formula. Define
```
c(x)=min_(b≥2) [−b log x + log(b!)]/(b−1),  0<x≤1,
C = ∫_0^1 c(x) dx .
```
Then
```
lim_(n→∞) (M_n/n!)^(1/n) = 1/C ≈ 0.43964325203.
```
The optimal large queue rises with decreasing multiplicities, pauses with multiplicity one at maximal height, then drains without placements. Keeping only one multiplicity omits both the variable rise and the plateau.

## Sorting and the variational upper bound

A schedule starts at q=0. A multiplicity b contributes binom(q+b,b) and moves the queue to q+b−1. Its nonnegative path has n steps, ends at zero and places n occurrences. The product for consecutive choices a then b divided by the product after their swap is (q+a)/(q+b) whenever both orders are feasible; this follows by canceling factorials. Moving the larger choice first preserves feasibility. Thus an optimizer can be sorted into a rising staircase (b≥2), a plateau (b=1) and a drain (b=0).

Let H be the height reached. Each rising step from q to q'=q+b−1 contributes at most (q'+1)^b/b!, so, putting x=(q'+1)/(H+1), its log cost relative to b log(H+1) is at least (b−1)c(x). Plateau steps contribute exactly H+1 and drain steps one. There is an elementary witness with log M_n≥n log n−O(n), for instance the earlier doubled construction. Since each step is also bounded by (H+1)^b/b!, a maximizing path has H bounded below by a positive multiple of n, and max b=o(n); otherwise a single factorial denominator would lose order n log n. Also H≤n. The right-endpoint ramp sums for c therefore give at least HC−o(n): on any fixed [ε,1] their mesh tends to zero, and the dropped integral from 0 to ε tends to zero because c is nonnegative and is bounded above by −2 log x+log 2. Thus
```
log(M_n/n!) ≤ n[1+log(H/n)−C H/n]+o(n) ≤ −n log C+o(n).
```
The last inequality is exact maximization in the positive real height-to-length ratio.

## A matching construction with a plateau

First restrict b to 2,…,B for fixed B≥3. Let c_B be the restricted lower envelope, C_B its integral, and let A_B be the integral of the selected placement rate b/(b−1). Ties are negligible. One has A_B≤5/3: b=2 can minimize only when x≥2/3 (compare b=3), and elsewhere the rate is at most 3/2. Also C_B>A_B. Indeed for y=−log x, all b≥3 have intercept log(b!)/(b−1)≥log(6)/2, so
```
c_B(e^(−y)) ≥ y+min(y+log 2, log(6)/2).
```
Integrating against e^(−y) gives at least 1+log(6)/2−(log(6)/2−log 2)^2/2 >5/3.

Given large n, use height H=floor(n/C_B). Traverse the finitely many phase intervals of c_B, raising by b−1 in the interval where b is optimal. Rounding each transition and adjusting the final height need only O_B(1) steps. This rise places H A_B+o(H) occurrences, fewer than n. Fill to n using b=1 steps at height H, then use H zero steps. The equality of total occurrences n and net queue displacement zero ensures there are exactly n steps. For bounded b the log weight of a rise step is b log(q'+1)−log(b!)+O_B(1/(1+q)); the errors sum to O_B(log H). The integral at the first interval is valid by Stirling or the integral test for log, even at x=0. Consequently the schedule has
```
log(weight) = n log(H+1)−H C_B+o(n).
```
This gives a normalized exponential rate at least 1/C_B. By dominated convergence C_B↓C, which proves equality with the upper bound.

## The exact phase boundaries

In y=−log x the line for b crosses the line for b+1 at
```
y_b=(b−1) log(b+1)−log(b!).
```
These breakpoints increase strictly, since y_(b+1)−y_b=b log((b+2)/(b+1)). The slopes decrease, so every b is selected on the interval [y_(b−1),y_b], starting at y_1=0. Integrating each linear segment against e^(−y) yields the displayed numerical rate; the tail after y_B is at most e^(−y_B)(2(y_B+1)+log 2). The rate uses only the ordinary slope-one companion flag model, not a Witt or geometric comparison.
