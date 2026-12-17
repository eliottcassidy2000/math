# Four bounded ledger entries via a primitive octahedral lattice

The [three-coordinate hexagonal pack](https://github.com/eliottcassidy2000/math/blob/9782bf215a92fe8392fe3e995d6594e28fca77a0/research/erh-three-bounded-ledger-integer-packing-hexagonal-constant.md) has a four-coordinate analogue. For four independent integral-basis digits in [−B,B], an explicit positive integer bank has largest weight
```
(152/27) B³ + O(B²),
```
versus the positional bank's 8B³+O(B²). The coefficient 152/27 is sharp if the four weights are asymptotically equal in ratio. For unrestricted ratios, a universal lower coefficient is 16/3; the small interval between these two coefficients is not closed here. In the analytic application weights are normalized coefficients before multiplying in centralizer factors.

## Explicit primitive bank

Let t be the smallest positive integer with 6(t−1/2)>2B and t not equal to 2 mod 3. Take the signed maximal minors, with positive leading sign, of this 4 by 3 matrix:
```
       [  4t+1  −6t      0   ]
       [  0      4t+1   −6t  ]
       [  2t     2t      2t+1]
       [ −6t     0       4t  ].
```
The resulting weights are
```
152t³+44t²+6t,
152t³+44t²,
152t³−32t²−4t,
152t³+44t²+10t+1.
```
They are positive and primitive: the first difference is 6t, the last weight is 1 mod t and odd, and its reduction modulo 3 is nonzero for t=0,1 mod 3. Thus the columns already generate their full integral kernel. In detail, a Bézout vector for the four minors completes the columns to determinant ±1.

Write the matrix as tR+P where P is the top three identity rows with zero fourth row. The top square part of R has determinant 152, and the largest absolute row sum of its adjugate is 68; therefore |z|∞≤(68/152)|Rz|∞<½|Rz|∞. Every nonzero integer z has |Rz|∞≥6. A direct finite certificate is enough: if |Rz|∞<6 each coordinate of z has absolute value at most 2, and checking the 124 nonzero triples in that box excludes the inequality. Consequently |(tR+P)z|∞≥6(t−1/2)>2B, and no difference of two input cubes vanishes under the pack. The largest weight has the stated leading term since t=B/3+O(1).

## What the octahedron proves, and what it does not

If w is a primitive weight vector with maximum c, project the kernel onto the other three coordinates. Its determinant is c. After scaling by D=2B+1 this projected lattice avoids the interior of the body
```
|x_i|≤1 (i=1,2,3),    |a₁x₁+a₂x₂+a₃x₃|≤1,    a_i=w_i/c.
```
When all a_i=1, this body is the octahedron with three pairs of opposite vertices (1,1,−1),(1,−1,1),(−1,1,1) and their negatives. Its volume is 16/3. [Minkowski's optimal octahedral lattice density, as treated by Betke and Henk](https://arxiv.org/abs/math/9909172), is 18/19, so its critical determinant is (16/3)/(8·18/19)=19/27. If the ratios merely tend to one, the body contains a copy of that octahedron scaled by 1/(1+Σ|1−a_i|), giving the same asymptotic lower bound 152/27 for c/B³. The displayed integer bank attains it even with primitivity, a separate issue from real lattice packing.

For unrestricted a_i∈[0,1], this body's volume is still at least 16/3. For independent uniform x_i∈[−1,1], average the indicator of |Σ a_i x_i|≤1. Holding out any one summand, the sum of the others has a symmetric unimodal distribution (convolution of symmetric uniform densities preserves it). Its mass in a length-two interval decreases as the interval moves away from zero. The averaged mass with the held-out uniform summand is therefore nonincreasing in its coefficient. Hence all coefficients one minimize the volume. Applying the elementary packing area argument in three dimensions gives c≥D³(16/3)/8, i.e. the universal leading coefficient 16/3. It does not give octahedral density for tilted sections with general ratios.

This is an integer encoding of formal bounded ledgers, not a new estimate for actual window samples or a claim about which formal ledgers occur.
