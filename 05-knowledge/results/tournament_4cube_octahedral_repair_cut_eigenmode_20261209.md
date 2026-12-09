# Four-dimensional checkerboard obstruction and its octahedral repair

Continuation of the [3D marked turbine: tetrahedral packing, Dehn invariant, and dyadic refinement](tournament_cube_dehn_chair_marked_refinement_20261209.md). Chair44 is used for the idea of checking contacts *and parent marks*, not as a claim of aperiodicity or as a source of these polyhedra.

## 1. Matching child faces fails to preserve a parent face in every dimension at least four

Take the even-vertex parity core in \([0,1]^d\) and its odd corner simplices, with the old interface at odd \(v\) given by \(\|x-v\|_1=1\). The standard parity-polytope inequalities are the cube inequalities together with \(\|x-v\|_1\ge1\) for removed vertices \(v\); see [Araujo–Casagrande](https://arxiv.org/abs/1602.02372). In child \(x=(a+z)/2\) this interface is \(\|z-v\|_1=2-d_H(a,v)\). Adjacent children must opposite-toggle their local parity on the shared parent facet, giving the same two checkerboards as before.

In the child \(a=v\) touching the old removed vertex, the old face is the local radius-two plane. In dimensions \(d\ge4\), the point whose distances in every coordinate from \(v\) are \(2/d\) belongs to this plane and is strictly inside **both** parity cores: it is interior to the cube and at \(\ell^1\) distance at least \(\min(2,d-2)\ge2\) from every cube vertex. Thus the old marked face crosses a child central piece for either choice. The dimension-three trick cannot be reused unchanged.

## 2. Eight octahedral cuts repair dimension four, with no new cuts through exterior facets

Let \(D\) be the 16-cell (the even-vertex core of the unit four-cube); \(U\) the corner 4-simplex; \(H\) either half of \(D\) across its equatorial regular octahedron, perpendicular to an opposite-vertex pair. Choose global even parity in the doubled grid. In each of the eight offending children \(a=v\), split the central 16-cell on the old radius-two plane. The six radius-two vertices give a regular octahedron; \(v\) and its antipode lie in the child core and give the two congruent pyramids above and below that octahedron. Each exterior facet belongs entirely to one side since it contains one of those two apexes plus a triangular face of the octahedron. No exterior facet is cut in its relative interior. In a child with Hamming distance one from the old removed vertex the plane is at radius one and is already a corner facet; at larger distances it cuts no interior. Thus one new cut in each of eight child cores suffices, and each of those cores necessarily needs a cut within this fixed checkerboard construction.

The substitution at half linear size is
\[
D\to8D'+8H'+64U',\qquad
H\to D'+10H'+32U',\qquad
U\to H'+8U'.
\]
For \(U\), its incident child contributes one \(H'\) and four \(U'\); its four inward face-neighbors contribute one \(U'\) each. Subtract the eight old \(U\) rows from the whole four-cube count to obtain the \(D\) row. To recover \(H\), pick the old equator \(\sum x_i=2\). The eight uncut child cores in \(D\) have even child addresses; at address weight 0 the core is inside, at weight 2 the six cores bisect, and at weight 4 the core is outside. The eight \(H'\) pieces already in \(D\) have odd addresses: the four of weight 1 lie inside. The \(U'\) pieces are uncut by the equator since each has odd global apex sum and even neighbor sums within one of it; complement pairs divide them equally. Independently checked all these counts by enumerating the 16 child address sets and testing their vertices in the parent linear inequalities.

## 3. Volume really sees 16; the scale-6 contrast is purely a seam mark

With row order \(D,H,U\), the substitution matrix has right eigenpairs
\[
16:(16,8,1),\qquad 6:(-24,-2,1),\qquad 4:(-8,-4,1).
\]
The first is the volume vector in units \(1/24\). For the second there is a stronger identification of what it cannot be: its left eigenvector is \((1,-2,0)\), so the formal difference “one \(D\) minus two \(H\)” is copied six times at the next scale. But the equatorial cut gives \(D=H\sqcup H\) by two congruent pieces, so **every rigid additive valuation kills exactly this formal difference**, regardless of how it scales. Thus the scale-6 mode can only matter before quotienting by the marked-cut relation; it is a genuine seam ledger, not a new volume or Dehn invariant.

The scale-4 vector respects \(D=2H\) as an identity of cut valuations, but is not the unmarked codimension-two Euclidean Dehn expression \(\sum_F\operatorname{area}(F)\otimes[\theta_F]\): that expression is zero for all these tiles. For \(U=\operatorname{conv}(0,e_1,e_2,e_3,e_4)\) the angles are \(\pi/2\) or \(\pi/3\). For a standard cross-polytope the adjacent facet normals differ in one of four coordinates, giving internal angle \(2\pi/3\). Its octahedral half has old angles among the side facets and \(\pi/3\) against the equator, since a side normal has first component \(1/2\) when the equator is \(x_1=0\). All these are zero modulo \(\pi\mathbb Q\). No geometric interpretation for the surviving scale-4 count mode is asserted.

## 4. The parity packings read a literal four-switch tournament signal

For either parity packing, interpolate a function \(F\) on the cube vertices affinely on the corner simplices. In the central polytope triangulate with its own vertices and average that interpolation over the symmetries of the chosen parity. The integral is independent of the central triangulation after averaging. A removed-parity vertex has integrated weight \(w=1/((d+1)d!)\) from its own corner simplex alone. By symmetry, each retained vertex has weight \(2^{1-d}-w\), since the total integral of 1 is 1. Hence the difference of the two normalized integral reads is
\[
 I_{\rm even}(F)-I_{\rm odd}(F)
  =\left(2^{1-d}-\frac{2}{(d+1)d!}\right)\sum_{b}(-1)^{|b|}F(b).
\]
This remains true in a cuboid under normalized affine transport. In dimension four the factor is \(13/120\).

On five tournament labels, mark the four comparisons along any undirected spanning path, with a coherent orientation as the reference. In the [odd-cycle packing formula](https://arxiv.org/abs/2307.05569), only packs using all four marks survive the alternating sum. Such a pack is a spanning 5-cycle, and the fixed comparison of the two endpoints chooses exactly one coherent orientation. Its alternating sign is positive either way (0 or 4 flips). Consequently the full contrast is \(2\) for every setting of the other six arcs, and the two packing averages for Hamiltonian count differ by **\(13/60\)**. Compare the earlier four-label cubic contrast, which is zero on the count and nonzero only after squaring the count. These are statements about named switches and averaged geometric interpolation, not unmarked Hamiltonian counts on tiles.
