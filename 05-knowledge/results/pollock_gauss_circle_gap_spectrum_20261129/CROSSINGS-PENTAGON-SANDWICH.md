# Crossing axes and the pentagon boundary: 2,4,6,8

This extends the [odd-cycle rank ladder](ODD-CYCLE-RANK-RELAYS.md), the [\(K_5/K_{3,3}\) flow chart](KURATOWSKI-RANK-36.md), the [Kuratowski–Petersen comparison](../moore_crossing_kuratowski_primitive_triples_20261202/README.md), and the [Fermat polygonal versus simplex budget](../pollock_simplex_axis_20261203/README.md).

## 1. Crossing number separates count from dimension

For \(n\) vertices on a strictly convex planar polygon, each set of four determines one crossing of \(K_n\). There are \(\binom n4\) crossing **pairs** (generic positions make the crossing locations distinct). This is a 4-simplex number, even though the drawing lives in dimension 2. The four counts endpoints, not ambient coordinates. Conversely, one more ambient dimension removes every crossing of a finite graph with straight edges: put the vertices at distinct points of the moment curve \((t,t^2,t^3)\). Four are never coplanar by the Vandermonde determinant, so disjoint edges cannot meet. Thus increasing count forces a simplex growth pattern under the planar convex constraint; increasing ambient dimension changes the constraint itself.

For \(K_{m,n}\) on a circle, a crossing requires two vertices of each color. A quartet gives a crossing exactly when its colors do **not** alternate. For a pair of red vertices let \(t\) be the number of blue vertices on one open arc between them. That pair has \(t(n-t)\) alternating blue choices. Fix a red step of \(k\) out of \(m\) around the circle. The \(m\) associated blue counts sum to \(kn\), and concavity of \(t(n-t)\) says this step contributes most when the counts differ by at most one. That is attainable *simultaneously at every step*: use blue gap sizes
\[
\lfloor (i+1)n/m\rfloor-\lfloor i n/m\rfloor.
\]
Every block of consecutive gaps telescopes to one of the two rounded values. So a balanced mechanical word exactly minimizes convex crossings. For \(m=n\) this is ordinary alternation and the minimum is \(n\binom n3\). For \(m=3\) with three gap sizes \(b_1,b_2,b_3\), the minimum is \(3\binom n2-n^2+\sum_i b_i^2\) at the balanced triple.

Freeing the convex placement gives an elementary exact count \(\operatorname{cr}(K_{3,n})=\lfloor n/2\rfloor\lfloor(n-1)/2\rfloor\). In a good drawing, the \(n\) degree-three vertices have one of two rotational orders of the three neighbors. Any pair with the same order contributes at least one crossing between their incident edges: absent such a crossing, their three paths would draw a planar theta with opposite rotation orders at its two tips. Counting same-order pairs and balancing the two classes gives the lower bound. For the upper bound put the three vertices on the two open halves of the horizontal axis, split as \(1+2\), and place the other \(n\) vertices on the halves of the vertical axis, split as evenly as possible. A crossing occurs exactly once for each choice of two endpoints on each of the two rays bounding a quadrant; a small generic perturbation separates crossings. Hence on odd \(n=2k+1\) the formula is the **square** \(k^2\), and on even \(n=2k\) it is the **twice-triangular** \(k(k-1)\).

| Graph | Independent planar cycle rank | Minimum ordinary crossings | Minimum with all vertices convex |
|---|---:|---:|---:|
| \(K_5\) | 6 | 1 | 5 |
| \(K_{3,3}\) | 4 | 1 | 3 |
| \(K_{3,5}\) | 8 | 4 | 14 |
| \(K_{3,19}\) | 36 | 81 | 273 |

For completeness, \(K_5\) has one straight-line crossing on \((0,0),(8,0),(0,8),(1,1),(1,2)\): the two segments are \((0,0)\!-\!(1,2)\) and \((0,8)\!-\!(1,1)\). Its lower bound follows from \(10>3\cdot5-6\). The odd crossing parity on \(K_5\) and \(K_{3,3}\) remains an invariant under deforming the drawing; see [the standard parity argument](https://math.mit.edu/~djk/18.310/Lecture-Notes/kuratowski_notes.pdf#page=3). These counts do not assert an improved bound on the conjectural Moore graph.

There is a finer Petersen link. The graph of candidate independent crossing pairs of \(K_n\) is \(KG(n,2)\): each four vertices give three candidate matchings, exactly one realized in convex order. At \(n=5\) this candidate graph is Petersen. The five realized crossings are the edges of the \(C_5\) on the diagonal-label vertices of Petersen. In regular position their crossing locations are the vertices of the central pentagon of the pentagram. Thus changing the embedding changes which candidates are realized, while the five-slot combinatorics and parity can be tracked independently.

## 2. The first ordinary twin-prime center and the dyadic side rail

The \(5,7\) pair is centered at 6, the first twin-prime center divisible by 6, not the first center of a genuine twin pair (4 is earlier). Among even central labels not divisible by 6, one neighbor is divisible by 3, so \(4=(3+5)/2\) is the only actual exception. The centers \(2,4,8\) give respectively \(1|3,3|5,7|9\): a unit boundary, a true pair, and a prime/prime-power pair.

There is a precise strengthened dyadic statement: **4 and 8 are the only powers of two with both neighbors prime powers greater than one.** For even exponent \(2j\), \(2^{2j}-1\) is a multiple of 3; its coprime odd factors \(2^j-1,2^j+1\) can multiply to a pure power of 3 only if the first is 1. This forces \(j=1\). For odd exponent \(r\ge3\), \(2^r+1\) is divisible by 3; if it is \(3^a\), reduction mod 8 forces \(a\) even. Then \((3^{a/2}-1)(3^{a/2}+1)=2^r\), so the two powers of two differ by 2 and must be 2 and 4. Thus \(r=3\). No appeal to the full Catalan theorem is needed.

For every even center \(m\), the pair \(m-1,m+1\) also gives the primitive triple \((m^2-1,2m,m^2+1)\). The boards \(2,4,6,8\) give
\[
(3,4,5),\quad(15,8,17),\quad(35,12,37),\quad(63,16,65).
\]
At center 6 the 5 and 7 rails therefore come with the odd-leg packet \(35=5\cdot7\). They separate the two rank-six models from the preceding note: the golden metric carries the physical fivefold action but no order-seven isometry; the seven-slot lattice carries both as different, noncommuting operator choices. The fact that they are twin primes does not make their two representations interchangeable.

## 3. Six smaller regular pentagons really fit

Normalize the outer regular pentagon \(P\) to circumradius 1 and write \(\varphi=(1+\sqrt5)/2\), \(r=1/\varphi^2\). Put a scale-\(r\) copy at every vertex \(v_i\), with center \((1-r)v_i\) and the same orientation as \(P\). Put the sixth copy at the center with opposite orientation, \(-rP\). The latter is exactly the central pentagon traced by the \(K_5\) diagonal crossings: its inradius is \(\cos72^\circ\) and its circumradius is \(\cos72^\circ/\cos36^\circ=r\).

Each corner copy lies in \(P\) by convexity. For adjacent corner copies, project on their side direction. The projection width of \(P\) there is \(\varphi\) times its side length, and the centers separate by \(1-r\) times the side length. The identity \(1-r=r\varphi\) separates the interiors. The nonadjacent center distances exceed \(2r\), so even their circumdisks are disjoint. For the central copy and the corner at \(v_i\), project onto \(v_i\); the center copy's maximum is \(r\cos36^\circ\) and the corner copy's minimum is \(1-r-r\cos36^\circ\). These coincide since \(2\cos36^\circ=\varphi\). Both supporting face midpoints lie on the radial line, so increasing \(r\) makes them overlap in this placement family. This proves the exact scale for the prescribed symmetric pattern, not global optimality over every possible placement.

All six smaller pentagons are congruent and cover \(6/\varphi^4=87.5388\ldots\%\) of the container. The crossing count determines the marked central tile, not an equality of packing fractions and crossing numbers.

## 4. Why finite exact regular tiling fails, and how deformation repairs it

At an interior point of a straight container side, any incident tile corner must contribute to angle sum \(180^\circ\). For regular pentagons \(108^\circ\) cannot occur there: another tile corner overfills the angle, and a flat tile edge uses all of it. Thus there are no boundary junctions and every outer side is one tile edge. At a convex corner of the outer polygon there cannot be two angles \(>90^\circ\); consecutive boundary sides must belong to the same tile. This proves a stronger fact: no nontrivial finite tiling of a strictly convex polygon by convex tiles **all** of whose corner angles exceed \(90^\circ\) is possible. In particular smaller regular pentagons cannot tile a regular pentagon exactly, even at unequal scales, and arbitrarily small angular deformations of \(108^\circ\) cannot remove that obstruction.

Here is an exact **equal-area** tiling by six convex pentagons once one allows a finite deformation.

1. Join the center to the five side midpoints \(M_i\), making five kites. Let \(m_i=tM_i\) be vertices of an inner pentagon. Cut off the five kite tips along the inner edges \(m_i m_{i+1}\). There are five congruent convex *irregular* rim pentagons and one regular hub. Choose \(t=1/(\sqrt6\cos36^\circ)\) so the hub has a sixth of the area. All six areas agree.
2. If the outside cuts are kept at the midpoints, perturbing the five inner radii cannot preserve equal areas unless they stay equal: the wedge areas are proportional to \(t_it_{i+1}\), and those five products being equal forces \(t_{i+2}=t_i\). This is a genuine **odd-cycle rigidity**, not a regularity convention. On an even wheel one can alternate two radii.
3. Release the midpoint marks. Perturb the hub to a convex irregular pentagon and rescale it back to the original area. Let the five outside seam endpoints slide along their respective sides, with shifts \(\delta_i\) measured along the oriented sides. The rim area changes are exactly \(q_{i+1}\delta_{i+1}-q_i\delta_i\) where \(q_i>0\) is half the perpendicular distance of \(m_i\) to its outer side. This follows by the signed areas of the triangles added on each side of a seam, and is linear, not a first-order approximation. The differences give every list of five corrections of total zero, by partial sums around the cycle. Thus solve exactly for equal rim areas. For a sufficiently small perturbation the required shifts are small; all tiling cells stay strictly convex, remain irregular, and still tile the original regular container. An affine stretch of the entire construction makes the container irregular as well if desired.

None of the six tiles in the deformed construction is asserted to be similar to its container or to every other tile. For genuine self-replication with a **concave** irregular pentagon, the [sphinx rep-tile](https://journals.aps.org/prresearch/abstract/10.1103/PhysRevResearch.6.013227) gives the complementary positive example: a scale-two sphinx consists of four unit sphinxes, and iterating gives \(4^j\) tiles. This does not settle the problem for convex pentagonal rep-tiles. One can therefore preserve **five sides and exact area**, or **five sides and self-similarity with concavity**, without preserving all the constraints of the regular packing problem.
