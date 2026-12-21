# The mass-57 equality face forces a 343-point Steiner residue

Hadamard's [degree-57 endpoint minimum-mass theorem](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md) shows that equality S=57 in the negative endpoint means the ambient Moore graph contains an induced incidence graph of a projective plane of order 7. Under that additional equality hypothesis, the old 343-site register becomes a literal residual incidence geometry, not a numerical analogy.

Let P,L be its 57 points and 57 lines. In a diameter-two girth-five Moore graph of degree 57 there are 3250 vertices. Each exterior vertex has at most one neighbor of each of P,L: two neighbors on the same shore already share their unique internal common neighbor. Each nonincident cross pair (point,line) must have its unique common neighbor outside. There are 57(57-8)=2793 such pairs, and exactly 57(57-8)=2793 edges from each shore to the outside. Hence the exterior vertices divide into
- B: the 2793 nonincident point-line pairs, one vertex for each pair and adjacent to its two named coordinates;
- Z: the 343 remaining vertices, with no neighbor in P or L.

## Exact equitable residue

For z in Z, all 114 plane vertices are distance two. A neighbor in B provides paths to two of them; a neighbor in Z provides none. There are only 57 available neighbors, so all are in B, and each point and line is reached exactly once. In particular Z is independent.

For b in B, its named point p and line l are nonincident. Via these it reaches eight other points and eight other lines in two steps, in addition to its two neighbors. The remaining 114−2−16=96 plane vertices require paths through exactly 48 other B vertices, with each such neighbor supplying two new plane labels. Thus it has 48 B neighbors, 7 Z neighbors and 2 plane neighbors. The full quotient matrix in order P,L,B,Z is

    [0,8,49,0]
    [8,0,49,0]
    [1,1,48,7]
    [0,0,57,0].

All entries are forced. In particular every block b is incident to exactly seven residual sites.

## Steiner design and a code of matchings

Any two distinct Z vertices are nonadjacent and have a unique common neighbor, necessarily in B. Thus the sets N(b)∩Z as b ranges over B form a Steiner 2-(343,7,1) design, with repetition number57 and 2793 blocks. Distinct blocks differ because two common points would make a four-cycle. This is exactly the same 343=7³ register that appeared in the prior phase-clock and modular-table work, but now forced by geometry.

Moreover each z identifies a perfect matching M_z between P and L in the nonincidence graph of the projective plane: its 57 B neighbors give all points and all lines exactly once. Every allowed nonincidence pair occurs in seven such matchings, and any two distinct matchings agree in exactly one position (the unique common B neighbor). So the entire residue is simultaneously a 343-word permutation code of length57 and agreement exactly one, together with its Steiner design dual. This is a much sharper discrete target than the ordinary two-distance embedding.

This is conditional both on the degree-57 graph and on attaining the S=57 equality face, not a necessary property of every candidate Moore graph. A failure to construct this design would rule out the shortest-relation equality face only, not the graph itself. The relevant next test is whether the extra degree-48 adjacency on B can coexist with the permutation agreement and projective-plane incidence conditions.

## Forced block spectrum and third parallel-class rule

Let C be adjacency on the 2793 B vertices. Let U,V be the 57-by-2793 point/line coordinate matrices, R the 343-by-2793 residual incidence matrix, and N the original plane incidence matrix. The Moore identity reads

    RC=J-R; UC=J-U-NV; VC=J-V-N^T U;
    C²+C=56I+J-U^T U-V^T V-R^T R.

Thus each of the 343 R rows is a perfect independent 1-code of size57 in C; each closed neighborhood of C contains 49 blocks forming a parallel class on all 343 sites, plus a matching of the 49 points not incident to the line of b and the 49 lines not incident to the point of b. Euler's [two resolutions](https://github.com/eliottcassidy2000/math/blob/2c310dd92c2a0a70b5fb08f20ed2e0d7eb30f908/research/euler-moore-equality-plane-343-resolution.md) therefore admit a third exact requirement: a symmetric assignment of a parallel class containing each block, compatible with both marked point/line registers. No individual resolution alone asserts such simultaneous compatibility.

The row identity RR^T=56I+J gives rank343; C acts on its centered rows by -1, and on constants by 48. The matching property UR^T=VR^T=J makes the centered point and line row spaces orthogonal to the centered R rows. Also UU^T=VV^T=49I and UV^T=J-N. Because NN^T=7I+J, their joint centered row space has dimension112 (the cross singular values sqrt7 are strictly below49). By the displayed identities, C on this space has eigenvalues -1+sqrt7 and -1-sqrt7, each multiplicity56. On the remaining 2338 dimensions C²+C=56I, so the two eigenvalues there are 7,-8. Trace zero gives multiplicities1274 and1064 respectively. Hence the forced spectrum is

    48^1, (-1)^342, (-1+sqrt7)^56, (-1-sqrt7)^56, 7^1274, (-8)^1064.

It is consistent with the triangle-free trace identity and is not by itself a contradiction. It prices the compatibility of the shared 343 register and the 2793-block adjacency in an exact finite comparison.

## No regular abelian translation group can preserve the full 343 gluing

This excludes the most natural overly symmetric interpretation of the residue, without assuming any classification of projective planes. Suppose an abelian group H of order343 acts regularly on Z and preserves the entire marked gluing (Steiner blocks and their point/line labels, with incidence). It cannot exist. In particular if the design happens to be AG(3,7), its usual coordinate translation group cannot preserve both resolutions through the plane labels, even before imposing the B graph.

Proof: the action on the 57 plane points has a fixed point p, as orbit sizes of the 7-group are powers of seven and 57=1 mod7. The 49 nonincident lines at p correspond to a stable family of 49 Steiner blocks. A setwise block stabilizer in H has order at most7, since H acts regularly on the seven sites in a block (the orbit of any site under the stabilizer is contained in that block). Hence every block orbit has size at least49. This stable family is exactly one transitive orbit, with stabilizer of order7. Because H is abelian, that stabilizer fixes *all* 49 nonincident lines of p. Any other plane point x lies on seven lines not through p, so it is fixed as the unique intersection of any two of those fixed lines; p was fixed already. Thus the stabilizer fixes every point of the plane and consequently every line. It fixes every B block by its nonincident point-line label. Every Z site is the unique intersection of two incident distinct blocks in the Steiner design, so it fixes all Z as well. This contradicts the faithful regular action of a nontrivial stabilizer element. The argument is purely incidence-based; it does not presuppose a Desarguesian plane or an affine design.

The numerical decomposition 343=7³ therefore cannot be promoted to a regular commuting translation clock on the full marked object. What survives is the design and matching code, not an abelian coordinate symmetry. This rules out an additional symmetry assumption on the hypothesized equality face; it is still not a nonexistence proof for that face or the Moore graph.
