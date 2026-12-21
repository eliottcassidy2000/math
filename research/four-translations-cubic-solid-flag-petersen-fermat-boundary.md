# Quadratic polygon endpoints become cubic solid flags

The [four-translation classification](https://github.com/kanicoro0/regular-polygon-four-translations) uses marked rational translation differences and quadratic endpoint weights. The following extends its method to all even polygon orders with an odd divisor, and to equal-volume cubes and two cubic lattice Voronoi solids. Pieces are finite polyhedral unions, may be disconnected, and use translation only. No restriction on relative placement or rotation of the original solids is imposed.

## Odd-factor and Fermat rank rungs

Let V be the rational span of the q−1 differences of q translation vectors; let W=R²/V. In the [quadratic endpoint lemma](https://raw.githubusercontent.com/kanicoro0/regular-polygon-four-translations/main/paper/main.tex#L145-L223), vanishing of every directional endpoint tensor forces all projected radii to be ±a. If an odd prime ℓ divides n, sum ℓ equally spaced radii; their sum is zero, whereas ℓ signed copies of nonzero a cannot sum to zero. Thus all projected radii vanish for every even n that is not a power of two. Conversely for n=2^s the n/2 first radii are independent by the cyclotomic degree, so mapping them to1 and their opposites to−1 gives a nonzero quotient with every quadratic signal zero. This is the exact parity cutoff for that relaxation.

For square versus regular 2p-gon with p odd≥3, at most one side direction is shared (the latter has no perpendicular sides). Its shared signal also vanishes by summing over directions, since endpoint sums telescope around the polygon. Hence D_(2p)⊂V and a square edge lies in V. The [paper's rational span lemma](https://raw.githubusercontent.com/kanicoro0/regular-polygon-four-translations/main/paper/main.tex#L225-L350) gives disjoint radius spaces here: the only possible exceptional counts4,12 do not occur. Therefore **q≥φ(2p)+2**, in particular q≥p+1 for odd prime p. The five known Fermat prime rungs give 4,6,18,258,65538. The first is attained by the linked construction. A further Fermat prime would extend this lower-bound sequence; this is not a proof that one cannot exist.

## Cubic flag invariant

Choose an underlying plane P, a line d in P, a normal orientation n to P, an in-plane normal t perpendicular to d, and a direction along d. For every facet parallel to P, use the sign of its outward normal relative to n. Within that facet sum edge contributions parallel to d with sign of outward in-plane co-normal relative to t, then signed endpoint differences along d. Weight endpoints by f(x)=L([x])³ for rational linear forms on R³/V. The trace is additive: refine facets, internal facets cancel by the first sign, internal facet edges by the second sign, and subdivided edges telescope by the endpoint differences. The weight factors through V, so translated pieces preserve it. This proof applies to polyhedral unions including disconnected pieces.

In a centrally symmetric solid with centrally symmetric facets, take opposite face centers ±c, an opposite pair of edge midpoints at offsets ±u in each face, and the two endpoints of an edge with displacement e. The eight vertices have the form ±c±u±e/2. The alternating cubic difference is, up to sign,
```
6 L([2c]) L([2u]) L([e]).
```
All lower degrees cancel. It vanishes for every L iff at least one of the three displacement vectors is in V, since finitely many nonzero vectors can be made simultaneously nonzero under one rational functional. This is the third-order analogue of the linked planar endpoint test.

The tetrahedron already has nonzero signed facet area, unlike a cube. The octahedron, icosahedron, and dodecahedron have antipodal odd-sided regular facets. Pick an edge direction of one facet. It occurs once; on the antipodal facet both the outward plane sign and in-plane edge sign reverse, so the directional edge-length flag doubles. The cube's comparable flag is zero because parallel edges in each square cancel. Thus no other Platonic solid is translatively equidecomposable with a cube (even with no bound on translations).

## Rhombic dodecahedron: six K4 flags and six optimal planes

Normalize RD to |x±y|,|x±z|,|y±z|≤2, vertices ±2e_i and (±1,±1,±1). Its volume is16: in one octant order x≥y≥z, integrate 0≤y≤1, y≤x≤2−y, 0≤z≤y and multiply by48. Its rational displacement space is Q³. A cube of equal volume has edge length 16^(1/3); any nonzero rational combination of its edge vectors has squared norm 16^(2/3) times a positive rational, irrational. Thus its displacement space intersects Q³ trivially in every orientation.

Use tetrahedral lines u1=(1,1,1),u2=(1,−1,−1),u3=(−1,1,−1),u4=(−1,−1,1). Each of the six pairs {i,j} gives opposite rhombi with edge directions u_i,u_j and center direction n_ij=u_i×u_j. The cubic flag factors for both edge choices are the same up to scalar. A cube face can share at most one flag there, since the two rhombus edge lines are not perpendicular. So all six rhombus signals vanish. Set U=V∩Q³. It must meet at least one of {u_i,u_j,n_ij} for every pair.

A line hits at most three of these six triples. A plane with no body line would need all six normals, impossible. A plane with one body line needs the three normals associated with the remaining triple of body lines; these are independent since those three body lines form a basis. Consequently any successful plane contains two body lines (any three are independent), hence is exactly their span. Conversely the span of any two does hit all six triples: only the complementary pair remains, and u_i−u_j is orthogonal to its two body vectors. There are precisely six minimal planes, one per K4 edge.

Thus dim U≥2. All RD flags have vanished, so cube flags vanish as well, implying V contains a cube edge by the cubic factor rule. By disjoint rational spaces **dim V≥3, q≥4**. This does not produce a four-translation dissection; it classifies the least-rank candidate quotient for the RD flag part.

## Truncated octahedron: an extra rank is forced

Normalize TO to |x|,|y|,|z|≤2 and |x|+|y|+|z|≤3, vertices signed permutations of (0,1,2). Volume32 follows from the first-octant simplex volume (3³−3)/6=4, times8. The equal-volume cube has irrational squared edge length 32^(2/3), so again Q³ and its rational edge span are disjoint.

There are four opposite hexagon-face pairs with center lines c_i=u_i. In each of their face planes c_i^⊥, the three edge lines and three perpendicular opposite-edge-midpoint lines form six distinct rational lines. At most one edge line can be shared with the cube, since none of the hexagon edge lines are perpendicular. Therefore at least two flags here are unshared.

If U=V∩Q³ has dimension≤2 and misses c_i, those two flags force two independent in-plane lines into U, so U=c_i^⊥. But none of the three other tetrahedral normals lies in that plane, since their pairwise dot products are nonzero; their unshared flags would likewise force U to equal another, distinct face plane. If U contains all four normals, it already has dimension3. This contradiction shows **U=Q³**. All TO flags now vanish, shared or not, forcing the cube to have zero cubic signals and hence a cube edge in V. Disjointness implies **dim V≥4, q≥5**. Thus the planar four-translation miracle cannot extend to a cube and truncated octahedron. No construction at five is claimed.

## Positive prism lift and archive dictionary

Extrude the linked square/hexagon dissection through the common height equal to the square side: it is an exact four-translation dissection of a cube and equal-volume regular hexagonal prism. Four remain necessary even if candidate translations shift vertically: integrate the planar endpoint trace of each horizontal slice over height. Vertical shifts disappear under integration, while horizontal shifts factor through the rational span of their q−1 differences. For both prisms the trace is the common height times the base polygon trace, so the original lower bound applies.

The cubic trace distinguishes two existing lattice traditions rather than only counting faces: [FCC/BCC cubic parity](riemann-cubic-parity-petersen-odd-even-metagraph.md), [Pollock balanced cubic seams](weil-pollock-fcc-bcc-balanced-cubic-seams.md), and [translation within S residue](nemenyi-pollock-fcc-bcc-pythagorean-islands.md). The prior [Mondrian square/hexagon comparison](riemann-paley7-torus-heawood-riesel-mondrian.md) uses affine equal-area tiles, not translation-only direction preservation. The [Pythagorean ternary Moore veto](pythagorean-ternary-tree-rational-unit-components-and-moore-veto.md) likewise distinguishes generating directions from global realization. Euler's [Petersen curvature transition](euler-mondrian-four-translations-petersen-curvature.md) describes the intrinsic seam; this theorem prices the independent extrinsic translation seam.
