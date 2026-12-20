# Exact side-count parity in the far reciprocal ensemble

Start from the [universal far-column location law](https://github.com/eliottcassidy2000/math/blob/822550a5acc732a4bc4cd5d30fa44f024958ceb9/research/nemenyi-staircase-cofactor-joint-far-column-tails.md). For h far inactive names its limiting density is proportional to prod y_i² prod_(i<j)(y_i−y_j)² on [−1,1]^h. Let M be the number with y_i>0 (the number on the positive side).

* If h is odd, the parity of M is exactly fair by reflection.
* If h=2m, the parity of M favors the parity of m, with exact signed bias
```
E[(-1)^(M-m)] = D_m = prod_(a,b=1..m) (1 - 1/[4(a+b)^2]).
```
In particular Pr(M has the parity of m)=(1+D_m)/2. It is 31/32 at h=2, 92027/98304 at h=4, and tends to 1/2 with excess of order m^(-1/4). All large-h claims concern the limiting universal law: first send the far radius to infinity for each fixed active bank, then increase h.

The [one-side occupancy product](https://github.com/eliottcassidy2000/math/blob/e59425553d0fa49143fe6895ff487ca79e1664d6/research/gauss-staircase-far-side-cauchy-product.md) concerns a different statistic: all probes on the same side, rather than parity of the count on one side.

## Exact determinant

Use the [side-count determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/a55c29252fecc4474fa936f5c6f13b52723c6afd/abstract-concepts/reciprocal-far-probes-inverse-coordinate-ensemble.md), with one-sided moments (M_+)_(ij)=1/(i+j+1) and (M_-)_(ij)=(-1)^(i+j)/(i+j+1), 1≤i,j≤2m. The desired expectation before multiplying by (-1)^m is det(M_-−M_+)/det(M_-+M_+).

Reorder polynomial indices with the odd indices first. The denominator is block diagonal, and the numerator is off diagonal. Drop the common factor of two in every row. The blocks have entries initial odd/odd 1/(2a+2b−1), even/even 1/(2a+2b+1), and cross −1/(2a+2b). The numerator determinant is (-1)^m times the square of the determinant of the positive cross block. Apply the elementary Cauchy determinant identity to the three blocks. The row and column Vandermonde factors cancel. Each remaining factor is
```
((2a+2b−1)(2a+2b+1))/(2a+2b)^2 = 1−1/[4(a+b)^2].
```
The four-name check follows by multiplying the factors at a+b=2,3,3,4: D_2=42875/49152, hence (1+D_2)/2=92027/98304.

## The quarter-power scale

In log D_m, replacing log(1−u) by −u leaves an absolutely convergent double sum as m increases, because u²=O((a+b)^−4). Grouped by n=a+b, the sum of 1/(a+b)^2 is
```
sum_(n=2..m+1) (n−1)/n² + sum_(n=m+2..2m) (2m+1−n)/n²
= log m + γ + 1 − ζ(2) − log 2 + o(1).
```
It follows that m^(1/4)D_m converges to a finite positive constant, given by
```
exp(−(γ+1−ζ(2)−log 2)/4
    + sum_(n≥2)(n−1)[log(1−1/(4n²))+1/(4n²)]).
```
Thus even after the limit law forgets the particular active bank, it retains a measurable parity preference on the far side count. This is not a prime-gap law or an adaptive-tree optimality claim.
