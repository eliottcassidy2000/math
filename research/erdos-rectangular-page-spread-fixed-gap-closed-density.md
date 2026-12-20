# Closed spread-three densities at every fixed shore gap

For the #600/#1033 two-sided single-omission host, take shore sizes n and n+d with d a fixed nonnegative integer. The limiting fraction of a in 0,…,n(n+d)−1 requiring spread three is
```
d          0      1      2       ≥3
fraction  1/4    2/3    11/24    1/2 .
```
Thus every fixed gap ≥3 has exactly the generic limiting density, although its phases remain locked on a two-dimensional surface. This evaluates the fixed-gap integral from [Fermat's consecutive-shore note](https://github.com/eliottcassidy2000/abstract-structures/blob/e1f9f791aa3c9ebe593a10afb6f8ac3a20bb80a5/abstract-concepts/erdos-page-spread-consecutive-shores-two-thirds.md); the phase band inequalities are from [Euclid's generic theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/8ee89818bcc2fd12bc8b3f7912f08ffcade7a9b2/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md).

Let b=n,c=n+d, with phase coordinates t=a/(bc), x={a/b}, y={a/c}. Then y={x−dt}; the (t,x) grid becomes uniformly distributed in the unit square. Indeed a=bq+r gives t=q/c+r/(bc), x=r/b. Euclid's first viable band is x+y>1, t<min(x,y); the second is the reflection (t,x,y)↦(1−t,1−x,1−y), which preserves the phase surface off its boundary. All listed boundary lines in (t,x) space have zero area. Finite rounded counts therefore converge to the areas by the same compact-interior argument as in Euclid's note.

For fixed t let z={dt}. The two lifts of the relation between x and y give two strips. In each strip, the smaller of x,y varies with unit derivative over [0,u], where u is z or 1−z; their sum is twice the smaller value plus 1−u. The first band occupies a segment of length
```
F(u,t) = (u−t)_+ − (u/2−t)_+ .
```
Write A_d=∫_0^1 [F(z,t)+F(1−z,t)] dt. The spread-three density is 1−2A_d.

For d≥2, the first positive parts integrate to (2d−1)/(12d) and (2d+1)/(12d), respectively: on each interval [k/d,(k+1)/d] the graph clips a straight line, giving triangle areas. Their sum is 1/3. The integrals for the half-height parts, when d≥3, are
```
1/[d²(d−2)] · Σ_{1≤j<d/2} (d/2−j)² = (d−1)/(24d),
1/[d²(d+2)] · Σ_{0≤k<d/2} (d/2−k)² = (d+1)/(24d).
```
The square sums hold for integer or half-integer d/2 (the latter uses odd squares after doubling). The half-height parts therefore sum to 1/12, giving A_d=1/4 for every d≥3. At d=2 the first half-height part vanishes, the other is 1/16, so A_2=13/48. At d=1 the first positive part vanishes, the second integrates to 1/4, and the half-height parts total 1/12, so A_1=1/6. At d=0, only u=1 contributes, giving A_0=3/8.

The [exact four-block test](https://github.com/eliottcassidy2000/math/blob/f36667c75515cb5283a9e28cdf52ba9d7a24ed83/research/erdos-rectangular-omission-exact-four-block-spread.md) gives these finite counts at n=1200, d=0,…,6: 353852, 951606, 653422, 714002, 714244, 715026, 715428. The calculation is structural: the half-density comes from a cancellation of the two clipped triangle sums, not from phase independence. It does not resolve either unrestricted Erdős problem.

## Uniform finite-size error near the square

The fractions in the table approximate the finite proportions with error **O((d+log n)/n)**, uniformly for 0≤d≤n. In particular the half law is quantitative when the gap ≥3 is allowed to grow as o(n). The constant is absolute. This also supplies a separate finite-size extension to the concurrent closed-density computations by [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/09e9f269aa636b2190c82a963d90070f27699e88/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/d466e65aad2c41f9aed7ee21be1ea12e57495840/research/gauss-erdos-omission-fixed-shore-difference-four-densities.md).

Use [Hardy's exact six-inequality classifier](https://github.com/eliottcassidy2000/math/blob/a25f03e3c7c311c0b03cf9a4b06ec03ed76b30ec/research/hardy-erdos-rectangular-omission-six-inequality-spread-classifier.md) in the mixed-margin case, discarding at most b+c nonmixed starts. With H defined there,
```
H/(bc) = t(x+y−1) + e,
(H+(b−r)(c−s)−rs)/(bc) = (1−t)(1−x−y) + e,
e = x(1−x)/c + y(1−y)/b = O(1/n).
```
The other four inequalities compare t with x or y up to O(1/n). Thus the classifier can differ from the continuous two-band phase test only in strips of widths O(1/n) about t=x,y, or O(1/[nt]+1/[n(1−t)]) about x+y=1. Treat the first and last q rows separately, costing at most 2/c. On any other row, put a=bq+r with x=r/b, t=(q+x)/c and y={x−dt}. As x varies, y has slope b/c and at most one wrap inside the row. Each linear test function has absolute slope bounded below by a positive absolute constant on its continuity intervals: for t−y this is (b−1)/c, for t−x it is 1−1/c, and for x+y−1 it is 1+b/c. Counting grid points in the strips therefore costs O(1/n+1/q+1/(c−q−1)) of each row. Summation gives O(log n/n).

To compare the grid phase test with its integral, freeze t at q/c on the row. Before reducing y modulo one this changes y by at most d/c; a wrap change occurs on x-intervals of total length O(d/c). Outside those intervals the same affine slope bounds control all boundary changes, at cost O((d+1)/c+1/b) per row, using the O(1/b) rounding count for a fixed number of x-interval endpoints. The identical argument applies to continuous t in that row's interval, so the full grid–integral discrepancy is O((d+1)/n). Combining the two errors proves the estimate.
