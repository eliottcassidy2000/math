# Orthogonal uncovered columns require almost d missing centers

Extend the [two-hole middle-Walsh obstruction](https://github.com/eliottcassidy2000/math/blob/0cb982b858c1261c9ac11a5925ae68a03fb78d74/research/heraclitus-witt-two-hole-only-orthogonal-obstruction.md) to arbitrary deficit. Let d>=16 be a power of two, and take a distance-four parity shore with t>0 centers missing from size 2^(d−1)/d. The uncovered opposite shore W has td rows. Let G be the d-by-d Gram matrix of the coordinate sign columns on W. Then
```
tr(G²) >= td [d² + (d−1)(d−4)²].
```
In particular, if all coordinate columns are pairwise orthogonal, then
```
t >= ceil(1 + (d−1)(d−4)²/d²).
```
This is 10 at d=16, and d−7 at every power of two d>=32. No assumption of balanced individual columns is needed. For deficits below that bound, correlations must carry a quantitative amount of the hole information.

## A negative Walsh contribution costs squared dot product

Every size-d/2 Walsh sum on W vanishes: it vanishes on the whole opposite face and each deleted open-neighborhood contribution is multiplied by d−2(d/2)=0. Thus for each u in W the normalized middle Krawtchouk weights of all rows v sum to zero. At distance 2j the weight is
```
K(2j) = (−1)^j binom(d/2,j)/binom(d,2j).
```
For every negative K(2j), put s=d−4j, the sign-vector dot product of u and v. Then
```
|K(2j)| <= s²/[(d−1)(d−4)²].
```
At j=1 and its reflection this is equality. Reflect j to j<=d/4; d/4 is even and negative j are odd. At j=3 the comparison becomes 15(d−4)² <= (d−3)(d−5)(d−12)². It follows from (d−12)/(d−4)>=1/3 and (d−3)(d−5)>=143. At odd j>=5, d>=32 and |s|>=4. The absolute Krawtchouk weights decrease toward the middle, so use the j=5 bound 945/[(d−1)(d−3)(d−5)(d−7)(d−9)]. The comparison follows from d−9 >= .8(d−4), and 16·.8^4·(d−4)^2>945 for d>=32. These cases exhaust the negative weights.

The diagonal K(0)=1 requires total negative weight of at least one. Therefore each row u has off-diagonal squared-dot-product energy at least (d−1)(d−4)². Add its own d² and sum over u. For the sign matrix X the sum is tr((XX^T)^2)=tr((X^TX)^2)=tr(G²), proving the assertion. If columns are orthogonal, G=td I, and division gives the bound on t. In general subtracting d(td)² gives a lower bound on the sum of squares of the off-diagonal coordinate correlations.

This does not complete every shore with three or more missing centers. It rules out a larger class of candidate obstructions and gives a necessary correlation budget even for nonlinear shores.
