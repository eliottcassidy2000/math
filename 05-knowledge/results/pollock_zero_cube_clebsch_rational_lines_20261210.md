# The zero-cube Pollock slice is the Clebsch surface

2026-12-10. Geometric refinement of [Weil's fixed-cube bound](https://github.com/eliottcassidy2000/math/commit/d0910c62ea333fe0031333d1043e161128fc3c99). For centered quintets in [−R,R] with cube sum zero:

- There are Oε(R^(4/3+ε)) quintets **outside** the rational-line locus, which is precisely (0,a,−a,b,−b) up to permutation.
- The entire equal-square collision count in this cube slice is Oε(R^(7/3+ε)), including pairs with neither common entry nor common pair sum. If one quintet is line-supported and the other is not, the stronger Oε(R^(4/3+ε)) holds. Reflected off-diagonal collisions also number Oε(R^(4/3+ε)).
- Every rational affine two-plane of centered quintets contained in any single cube-sum slice is one of these 15 opposite-pair planes, and in particular its cube sum is zero.
- The 15 planes give precisely the 15 Petersen edges. After adjoining a sixth marked port their projective intersection graph is the graph of perfect matchings of K₆ joined by a common edge. Its abstract symmetry S₆ falls to S₅ when the actual concurrence geometry is retained.

These statements do not sum over cube moments or prove the five-tetrahedral Pollock conjecture.

## Cubic surface and integer counts

Set W={x∈Q⁵:∑x_i=0}. The projectivized equation ∑x_i³=0 on W is the Clebsch diagonal cubic. It is smooth: a singular point would have all x_i² equal, so the centered condition would require five signs ±1 to sum to zero (or all coordinates vanish). In the plane x₅=0 of W, its section is the three distinct rational lines associated to the three pairings of the other four coordinates into opposite pairs. The same description holds for each omitted coordinate. The full rational-line classification gives precisely these 15; the other 12 lines are over Q(sqrt 5), not Q. See Polo-Blanco–Top, *Explicit real cubic surfaces*, https://www.math.rug.nl/~top/potop.pdf, §4.1.

Applying [Heath-Brown's three-coplanar-line theorem](https://doi.org/10.4064/aa-79-1-17-30) to the cubic after eliminating the fifth coordinate bounds non-line integer points by Oε(R^(4/3+ε)); his theorem counts integer vectors, and alternatively the primitive version can be summed over the gcd since the exponent exceeds one. A line-supported list at fixed square sum M is determined up to ordering by a²+b²=M/2, hence has Oε(R^ε) choices. For an arbitrary list at fixed cube and square sums, Weil's fixed-entry divisor argument gives Oε(R^ε) choices per specified entry and hence Oε(R^(1+ε)) choices without the entry. Two line-supported lists therefore give at most Oε(R^(2+ε)) collisions overall, one line-supported and one non-line give Oε(R^(4/3+ε)), and two non-line give Oε(R^(7/3+ε)). The reflection x↦−x preserves the entire cube-zero slice and square moment; on a line-supported multiset it is diagonal. This gives the reflected bound.

## What the Petersen labeling does and does not forget

A line is specified by two disjoint edges of K₅ giving the opposite pairs, and the remaining vertex gives its zero coordinate. The Petersen graph is the disjointness graph of pairs in a 5-set, so these labels are literally its edges. Add vertex 6 and pair it with the zero coordinate, giving a perfect matching of K₆. Two distinct rational lines meet iff their perfect matchings share an edge:

* If they share an ordinary K₅ edge ij, their intersection is the point supported on i,j with opposite coordinates. For each such edge three rational lines concur at that point. There are ten such points.
* If they share the marked edge i6, the two lines lie in the plane x_i=0. All three such lines meet pairwise in **three different** points there: the union of two different opposite-pair matchings forces four surviving coordinates alternating ±a, and the third matching contradicts that alternation. There are fifteen of these ordinary rational crossing points, distributed three per plane.
* If their zero coordinates differ and they share no ordinary edge, simultaneous membership first forces the two zero coordinates and their mates to zero. A nonzero vector would have to be supported on exactly two remaining coordinates, which would force the ordinary edge they do not share.

Thus the 45 pairwise intersections occur at 25 distinct rational points. The abstract adjacency graph forgets which 5 cliques are nonconcurrent; its fifteen triangles are exactly the sets of three matchings using any one edge of K₆. To see this, if two matchings share edge e, on the other four vertices their two matchings are different, and every edge of one meets every edge of the other. Thus the only third matching adjacent to both must also contain e. Two of these abstract triangles share a vertex precisely when their corresponding edges are disjoint. Recover K₆ from this disjointness graph: maximal-size intersecting edge families are exactly its six stars of size five (an intersecting family without a common vertex has at most three edges). This gives automorphism group S₆. Concurrence singles out exactly the star of the hidden sixth label, leaving S₅. Equivalently the abstract matchings-versus-edges incidence is the Tutte–Coxeter graph, but geometric incidence distinguishes the five nonconcurrent triangles.

## Exact affine-flat rigidity

If an affine rational two-plane lies in a single cube-sum slice, its two-dimensional direction lies in the homogeneous zero locus and so projectivizes to one rational line on the cubic surface. In suitable coordinates the direction is (a,−a,b,−b,0). Expanding the cube sum of a fixed translate shows the square coefficients in a and b are 3 times the sums of the corresponding offset pairs. Constancy forces each offset pair to sum to zero; centering forces the fifth offset to be zero. Thus the plane itself is one of the displayed opposite-pair planes and the cube sum is zero.

There is a related rigidity statement without fixing the cube sum. The full centered five-against-five equality of square and cubic moments has **no four-dimensional non-diagonal real affine flat**. Indeed, along the direction of an affine flat, equality of top quadratic terms gives ||x||²=||y||². Projection to x is injective on directions; a four-dimensional flat is consequently a graph y=T x+b on the centered four-space, with T orthogonal. Cubic leading terms force T to preserve p₃. The maximum of p₃ on the centered unit sphere is attained exactly at the five normalized projections of the coordinate vectors: Lagrange multipliers give at most two values, with a positive value of multiplicity j and a negative one of multiplicity 5−j, and the cubic at that critical value is (5−2j)/sqrt(5j(5−j)), maximized only at j=1. Thus T permutes those five spanning points and is a coordinate permutation on W. The norm equality for the full translate then forces b=0. All four-dimensional affine flats are the ordinary permutation diagonal, so a quartic off-diagonal obstruction cannot come from a fixed affine-linear grid. This statement by itself does not bound genuinely curved or varying integer families.

## Lines in nonzero cube levels: a second bounded collision sector

Fix C≠0. Count equal-square, centered integer five-against-five collisions for which some alignment of their coordinates makes the **entire affine line joining them** lie in cube level C. This sector has Oε(R^(4/3+ε)) collisions, uniformly in C. Equivalently, on writing d=y−x and m=(x+y)/2, it is the sector where ∑d_i³=∑m_i d_i²=0 for some alignment: the cubic difference at the two endpoints then forces the linear term in the midpoint expansion to vanish too.

For any fixed rational direction d normalize to a primitive integer vector. The coefficient tests for an affine line x+td to stay in the cube level are
```
sum d_i³=0,   x∈W_d={sum x_i=0, sum x_i d_i²=0},
Q_d(x)=sum d_i x_i²=0,   sum x_i³=C.
```
In particular all such directions lie on the Clebsch surface. If the direction is not on one of the 15 rational lines, no d_i is zero (the x_i=0 section is exactly the three rational lines). Thus the diagonal quadratic form Q_d on real five-space is nondegenerate, and cannot vanish identically on the three-dimensional space W_d: its maximal totally isotropic dimension is at most two. W_d has dimension three, since all d_i² cannot be equal for a nonzero centered five-vector. The direction d is in the radical of Q_d|W_d, so the induced binary quadratic on W_d/Qd is nonzero (here Qd denotes the one-dimensional rational span of d). There are at most two projective null directions. The cubic descends on the quadratic zero locus modulo d by the coefficient tests, and along a fixed null ray scales cubically, so each null direction supplies at most one affine line at nonzero C. Therefore there are at most two such lines per off-Clebsch-line direction.

Two integer points in [−R,R]^5 on such a line force the primitive direction height H≤2R, and at most O(R/H) points lie on that line. At a specified square sum there are at most two points on the line, by strict convexity of the squared norm along an affine parameter. So each line contributes O(R/H) equal-square collisions, not O((R/H)^2). Heath-Brown gives Oε(H^(4/3+ε)) off-line directions up to height H. Dyadic summation yields Oε(R^(4/3+ε)).

For directions on the rational lines, write d=(h,−h,k,−k,0) up to permutation. If one direction pair vanishes, the other pair of entries varies oppositely and the other three entries are fixed, centered, and have product C/3. There are Oε(R^ε) such lines meeting the box by divisor counting. If hk≠0, let s,t be the sums of the two offset pairs and u,v their differences. The coefficient tests become h²s+k²t=0 and hsu+ktv=0. If s=0 then t=0 and the line has cube level zero, excluded. Otherwise u/h=v/k and translation of the line parameter gives a representative (s/2,s/2,t/2,t/2,−s−t). Hence
```
C=−3(s+t)(s²+3st+t²)/4.
```
Here s,t are integers for any line with an integer point, since they are invariant along the direction. For nonzero C, d₀=s+t is a nonzero divisor of −4C/3 (centered integer C is divisible by three); then st=−4C/(3d₀)−d₀² is fixed. The sums s,t and the direction ratio h²/k²=−t/s admit only a bounded number of ordered choices per divisor. Again Oε(R^ε) lines and O(R) points/collisions per line suffice. This is an algebraic line-contained sector, not a claim that all equal-cube pairs lie on a line in the level.

## Exact box-height main term for the rational-line collisions

Euler's radial count is R² log R/16 at cutoff a²+b²≤R². For the actual Pollock box |a|,|b|≤R the unordered off-diagonal rational-line collision count instead has the asymptotic
```
( log 2 / π² ) R² log R.
```
The angular factor matters because two different representations of the same norm must independently fit the square.

Identify (a,b) with a Gaussian integer. For nonzero z,z' of equal norm there is a unique rational rotation z'/z. Parametrize it by (a+ib)/(a−ib) for a primitive integer pair (a,b) up to simultaneous sign (the real and imaginary exceptional directions are included). Put r²=a²+b², φ=arg(a+ib) modulo π. On reducing the fraction in Z[i], the denominator has squared norm r²/δ, with δ=2 when both a,b are odd and δ=1 otherwise: a common Gaussian factor divides 2a and 2b, and the 1+i valuation is exactly one when both are odd. The integral vectors z carried to integral z' are precisely multiples of that reduced denominator, a rotated square lattice of covolume r²/δ.

Let A(θ) be the area of intersection of the unit square [−1,1]² with its rotation by θ. Counting lattice points in the overlapping box, excluding zero, gives
```
R² δ A(2φ)/r² + O(R/r+1).
```
The error is the boundary-cell estimate for a convex polygon of bounded perimeter in lattice units; it is uniform in the orientations. Any nonzero such z forces r≤2R since its norm is at least that of the reduced denominator. The summed error over primitive pairs r≤2R is O(R²).

Among all integer pairs the primitive both-odd density is (1/4)∏_(p odd)(1−p^(−2))=2/π², and the primitive opposite-parity density is 4/π². Möbius inversion in sectors gives the same densities angularly; this follows by first truncating the odd divisor sum and bounding the remaining tail by O(T²∑_(d>D)d^(−2)) in a radius-T disk. Thus the δ-weighted density is 8/π². Angular Riemann approximation and radial partial summation give
```
∑_(primitive ±pairs, r≤2R) δ A(2φ)/r²
   ∼ (8/π²) log R ∫_0^π A(2φ)dφ.
```
For 0≤θ≤π/4, subtracting the four equal corner triangles gives A(θ)=4(cosθ+sinθ−1)/(cosθ sinθ). With t=tan(θ/2), its integral on this interval is
`8∫_0^(sqrt(2)−1) dt/(1+t)=4 log 2`.
By the square's dihedral symmetry, ∫_0^π A(2φ)dφ=16 log 2. The ordered Gaussian-pair count therefore has leading coefficient 128 log 2/π². A generic sorted list (0,±a,±b) accounts for eight Gaussian choices; pass to two sorted lists by 8² and to unordered collisions by another factor two. The on-axis and equal-leg cases involve only O(R) possible norms and Oε(R^ε) partners per norm, and the diagonal sorted lists themselves number O(R²), neither affecting the logarithmic coefficient.
