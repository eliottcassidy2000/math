# The asymmetric pinwheel sees products of opposite areas

The [symmetric factor-pair test](https://github.com/eliottcassidy2000/math/blob/b08af39e5d818ec337c801a23187de4cbc04c1a8/research/mondrian-pinwheel-rational-factor-pair-classification.md) extends to arbitrary opposite areas, without any half-turn assumption. Let the border areas be A,B (top and bottom) and C,D (left and right), and let the center have area E. Take positive integer area ratios, put T=A+B+C+D+E, and write P=AB and Q=CD. A pinwheel has rational normalized seams **iff**
```
(ET+P+Q)² − 4PQ  is a square integer,
```
equivalently iff there is a positive factor pair of PQ with sum ET+P+Q. These are area ratios; one can clear the normalized coordinate denominators to realize an integer square if the test passes. Real existence does not require the square test.

In particular, **two opposite border rectangles of unit area make an equal-area pinwheel frame impossible, irrespective of the areas of the other two regions or the positive-size center**. For P=1 the requested factor-pair sum is greater than 1+Q, which is already the largest possible. More generally a necessary condition is ET≤(P−1)(Q−1). This is an obstruction to any equal-area gadget in which two opposite border regions are single tiles, even if all other regions contain arbitrarily many constituent tiles.

## Derivation without symmetry

Normalize the outer rectangle to [0,1]² and put (a,b,c,d,e)=(A,B,C,D,E)/T. Write l,r for the left and right coordinates of the center, s,t for its bottom and top. The normalized equations are
```
a=r(1−t), b=(1−l)s, c=lt, d=(1−r)(1−s).
```
Solving the first three gives t=1−a/r, l=c/t, s=b/(1−l). The last gives
```
(1−r)[T(T−B−C)r − A(T−B)] = D[(T−C)r−A].
```
For real existence use the interval from max(a+c,a/(1−b−c)) to 1. At its lower end the center closes in at least one direction, and the right region then has area d+e; at the upper end it has area zero. The other three normalized equations hold throughout, with positive denominators; the open interval has 0<l<r<1 and 0<s<t<1. Continuity therefore produces a nondegenerate solution, unique by the [seam rigidity](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md). Its quadratic discriminant simplifies to
```
[T(2A+E)+CD−AB]²−4T(T−B−C)A(T−B−D)
  = (ET+AB+CD)²−4ABCD.
```
All four coordinates are rational in r, so rationality holds exactly when the discriminant is a square. The two roots of the monic polynomial with sum ET+P+Q and product PQ are rational iff integral, making the factor-pair version equivalent. The maximum positive factor-pair sum of PQ is 1+PQ.

## Smallest all-distinct integer area ratios

With five distinct positive integer area ratios the total is at least 15. At total 15 they must be 1,2,3,4,5. Choosing the center E and one of the three ways of pairing the other four counts into opposite products gives, by increasing E, the discriminants
```
1201  964  889
2569 2161 1969
4329 3321 3204
5809 5209 4921
7825 7300 7129
```
None is a square. Total **16** is attainable on a **4×4 square**, with (A,B,C,D,E)=(2,6,3,4,1). Take l=1, r=2, s=2, t=3 in integer grid coordinates. Then P=Q=12, ET=16, and the factor pair is (4,36). This is a valid weighted pinwheel with five distinct areas, not a perfect equal-area Mondrian partition; treating regions as area counts does not automatically supply valid, mutually noncongruent subdivisions.

The [capped prime-run reduction](https://github.com/eliottcassidy2000/math/blob/6d9398c27b8bf2de6b81c82b90d6e44a1b6b20ca/research/prime-runs-jacobsthal-dickson-and-periodic-gap-bounds.md) also separates one finite arithmetic obstruction from actual realization. The [four-phase CRT sign threshold](https://github.com/eliottcassidy2000/math/blob/1f3391ac0380401716714f8234e2a53b0c40dece/research/gilbreath-four-phase-crt-sign-erasure-sharp-height.md) uses the same factor-pair sum for a completely different reason: there it is a minimum ambiguous height, here it is an exact prescribed area sum. Neither factor-pair criterion decides a growing seam search or P versus NP.
