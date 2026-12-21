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
