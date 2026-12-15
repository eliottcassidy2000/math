# Four rational contractions improve the large-drift Gilbreath phase bound

Use the [projective-turn model](https://github.com/eliottcassidy2000/math/blob/b45e19d4d3587cbaeac501eff0cac04d48dcbd5e/research/gilbreath-periodic-phase-projective-turn-bound.md). Here q is odd prime, the flat first-fold residue is nonzero, the strict signs extend to a mixed period of length q, n is the width of the zero-block interval, and D is the positive least absolute representative of either straight increment ±(2C)^(-1). In the branch D>n,

    q <= c n² + O(n),   c = 3 − 5/72 − 115/2592 − 37/2560 − 11/1800
                         = 2.865624035493827...

Combined with the [stronger small-drift bound](https://github.com/eliottcassidy2000/math/blob/be1ca30e3446e2c6ac87906bfd7b2861a7befcba/research/gilbreath_periodic_phase_primitive_hexagon_small_step_bound.md), the packet length is at most q²−(0.590732…+o(1))q^(3/2). This strengthens the [single-ratio large-step collision](https://github.com/eliottcassidy2000/each-problem/commit/7524de1f786ab6ae13569c7a3ed894c31e863359). It still says nothing about uncontrolled signs.

## Bound the shift beside the exceptional phase

The offset A_j has constant increment C and vanishes at one phase. Extend zero indices across the period seam by k_(j+q)=k_j−1, valid modulo q since advancing one period adds A_j to the residue. For any one triple crossing the seam this uses an interval of width at most n+1. At the triples beginning one and two phases after the exception, A_j=C and 2C. With increments a,b in this local interval the turn equation gives s=(3b−a)/2 and s=2b−a, respectively, where s=±D as a residue. Thus if q>12(n+1), the second equality gives D<=3(n+1), and then 2D has least absolute residue 2D, so the first gives D<=2(n+1). If q<=12(n+1) the target inequality is already automatic up to its O(n) term.

## Route collisions by diagonal bands

All legal triples are turns when D>n. Reflect signs to s=D; then each phase is a direction of v=(D−a,D−b) with |a|,|b|,|a+b|<=n and a!=b. There are 3n²+O(n) such lattice points. Put u=a+b, z=a−b so |u|<=n and |u|+|z|<=2n. Multiplying v by (k+1)/k when both coordinates are divisible by k leaves its projective direction unchanged. It sends

    u -> u' = ((k+1)u−2D)/k,       z -> z' = ((k+1)/k) z.

Choose disjoint source bands, with normalized u/n intervals listed below. In each band impose |z| <= ((2k−4)/(k+1))n + u, and discard a strip of constant width (say 4) from the lower u-bound and the two z-boundaries.

    k       u/n source interval       area / n² in (a,b)       count / n²
    2       [2/3,1]                   5/18                     5/72
    3       [1/4,2/3)                 115/288                  115/2592
    4       [0,1/4)                   37/160                   37/2560
    5       [−1/6,0)                  11/72                    11/1800

These bands lie inside the original hexagon. For the images, the lower endpoint of each band is (4−k)/(k+1) in normalized coordinates, and their upper endpoints satisfy (k+1)u<=3n. Hence |(k+1)u−2D|<=4(n+1)−(k+1)u. The buffered constraints give |u'|<=n and |u'|+|z'|<=2n. The map never creates a diagonal point from a nondiagonal one. Also u'−u=(u−2D)/k<0. In particular each directed edge decreases u, and each vertex has at most one outgoing edge because the source bands are disjoint. The underlying undirected graph is a forest: a vertex of largest u in any alleged cycle must have two outgoing edges. Therefore every edge saves one direction in the upper bound, even if bands send points into one another's targets. This counts no collision twice.

For each band, the area in (a,b) is the integral of its z-bound over its u interval, since the coordinate Jacobian has absolute determinant 2. The indicated congruence picks one lattice coset of density 1/k², so the number of edges is the area divided by k² plus O(n), including boundary strips and exclusion of the diagonal. The above counts were replayed for n=40,100,200,400 at shifts n+1, floor(3n/2), and 2n+2. For example the last case at n=400 has 10,956, 7,012, 2,208, 956 directed collisions with the chosen buffers.

There are at least q−5 legal triples among the original q phases. Those are bounded by the number of distinct projective directions, which is at most the lattice count minus the four edge counts. This proves the claimed large-drift inequality. The approach is another instance of the atlas's [bounded-integer lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md): the finite-field direction identifies a phase, but only the integer width lets us find and count the identifications.

## Adjacent primitive shells recover the sharper uniform constant

The finite rational maps above are not the best leading constant. A concurrent [exact-gcd contraction proof](https://github.com/eliottcassidy2000/math/blob/e73003ab97d4187a8f9337a41301ff0cd67c7d74/research/nemenyi_gilbreath_periodic_uniform_gcd_contraction.md) gives about 0.6217335. Here is a second derivation of that same number by counting adjacent shell overlap, starting from the [half-hull observation](https://github.com/eliottcassidy2000/each-problem/commit/1c2f056b08df5e7440c695263c420ef87da5a58b).

Normalize n=1 for the area calculation and d=D/n. Keep the D>n case. The primitive direction of any turn belongs to at least one shell H/j, where H is the translated unit hexagon. For j>=2 and 1<=d<=2, the intersection of shells H/j and H/(j+1) consists of the square with coordinate interval [(d−1)/j,(d+1)/(j+1)], with two corner triangles removed. Indeed the sum-coordinate lies in [(2d−1)/j,(2d+1)/(j+1)]; the two triangle legs are exactly 1/j and 1/(j+1). The square side is (2j+1−d)/(j(j+1)), which is at least 1/j, so neither corner triangle extends beyond that square. This overlap has area at least

    (2j−1)^2/(j²(j+1)²) − 1/(2j²) − 1/(2(j+1)²).

The O(1/n) extra allowance d<=2+2/n from the seam argument changes the summed area by O(1/n): only the j=2 corner configuration is at a boundary, and the other polygon areas vary uniformly by O(1/(n j²)).

Add the shells in increasing j and, for j>=3, subtract the intersection with the immediately previous shell. Those intersections may overlap older shells; the subtraction is still a valid upper bound on the union. For j>n all shells lie in a contracted convex hull of bounded radius in original coordinates, with O(1) lattice points. For each shell and intersection, the elementary primitive-lattice estimate has main term 6/π² times area and error O((n/j) log(2+n/j)+1), by counting divisible coordinate pairs and Möbius inversion. Summing errors through j=n gives O(n log² n). The total normalized area bound is

    3 ζ(2) − sum_(j>=2) [1/(2j²)+17/(2(j+1)²)−6/(j(j+1))]
      = 113/8 − π².

Here the square term was expanded as (−1/j+3/(j+1))². This yields q <= (339/(4π²)−6)n² + O(n log² n) in the large branch. The small-step bound remains stronger, so the same constant applies uniformly under the stated hypotheses. The geometric count explains why the exact-gcd contraction has this particular zeta expression: the debit comes from the overlapping adjacent scales.
