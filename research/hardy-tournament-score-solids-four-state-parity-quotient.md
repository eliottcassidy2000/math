# The 3+1 parity quotient of the four-tournament score solids

[The October polyhedra audit](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md#62-the-n--4-shells-the-cuboctahedron-and-the-rhombic-dodecahedron) names the score shells and the FCC Voronoi solid. Here is an exact marked parity quotient of the single-arc flip graph, and where that quotient stops.

## Four parity states, one distinguished

For labeled outdegrees s_0,…,s_3, use the centered Hadamard coordinates

    x=s_0+s_1−3, y=s_0+s_2−3, z=s_0+s_3−3.

Their sum is 2s_0−3, odd. The 38 score vectors, with their tournament multiplicities, are:
* 6 axial points of squared length 1, with 4 tournaments each (strong);
* 8 points (±1,±1,±1), with 2 tournaments each (a triangle plus a source or sink);
* 24 signed permutations of (0,1,2), with 1 tournament each (transitive).

Thus the parity map from the 64-point orientation cube lands on the affine plane {100,010,001,111}. The 111 fiber consists of all 16 triangle-plus-apex tournaments. Each one-hot fiber has eight strong and eight transitive tournaments. It detects the 3+1 type exactly, but collapses strong and transitive types together in all three remaining fibers. After forgetting labels the distinguished point survives as a type and the three one-hot addresses merge into a single orbit.

A single arc flip toggles one of the three nonzero *even* vectors. Opposite tetrahedron edges toggle the same vector; the three pairs give the three directions. Hence each parity fiber has 16 vertices, and the quotient of the six-cube has two labeled edges from each parity point to each of the other three. The kernel of the linear part consists of edge subsets whose four vertex degrees have the same parity: boundary zero gives the three-dimensional cycle space, and a perfect matching is one representative of the other coset. In particular the four-bit kernel is not just the parity of the number of flips. A triangular flip and a matching flip both lie in it, with opposite flip-count parity.

## Which cubic reading lifts?

Interpret e and o as even and odd coefficients, and take the usual companion action **modulo 2**. The shared oee rule gives X³+1=(X+1)(X²+X+1). A companion matrix is the three-coordinate rotation in this case. It preserves the odd affine plane, fixes 111, and cycles the three one-hot points. For the actual integer rotation of these axes, all three coordinate solids are invariant: the cube (±1,±1,±1), the truncated octahedron signed permutations of (0,1,2), and the rhombic dodecahedron with the cube vertices and the six points ±2e_i. The cube and rhombic dodecahedron have two fixed vertices, while the truncated octahedron has none. The latter's lack of fixed vertices is lost mod 2 only if one also forgets that its fiber 111 is empty. The rhombic dodecahedron is a Voronoi cell for the *difference lattice*, not a score shell; its axial vertices reduce to 000 in this scale, outside the odd score plane.

The rotation of coordinates comes from cycling labels 1,2,3 while fixing 0. The 64 labeled tournaments have four fixed points under this permutation: the two orientations of the 3-cycle and the two choices of apex direction. The other 60 form twenty triples. The ooo companion instead has polynomial (X+1)³ and order four. It is not this rotation in a different frame. A genuine order-four automorphism of any finite tournament is impossible: a finite group element of even order has a power of order two, whose swapped pair would reverse its arc. The listed parity patterns with even constant term are singular as three-dimensional binary companion maps; neither they nor the ooo case may be read as the same invertible labeled tournament symmetry. This test does not identify the archival integral metric or a different nonlinear action for those patterns.

The signed-permutation point group on the three coordinates has a 3-direction action; sign changes vanish modulo 2. There is no order-five element in this group, nor in S4. This makes one precise version of the 3→5 transition: a three-vertex cycle with marked apex fits in a four-tournament, whereas a five-cycle rotation needs at least five labels. On five labels the cyclic tournament with arcs i→i+1 and i→i+2 realizes it, with its two difference shells two actual undirected pentagons. A Petersen graph also has a 5-cycle symmetry, but this is not an identification of that cubic graph, the degree-two odd cycles, or the five known Fermat primes.

## The 27-site stencil and an independent square-sum check

In Hadamard coordinates an arc reversal changes two coordinates by ±1 and leaves the third fixed. Among the 27 offsets in {−1,0,1}³, the 13 of even coordinate sum are the center and those twelve arc moves (the cuboctahedral FCC stencil). The central sheet z=0 of {x+y+z even} is square; on x+y+z=0, the six length-√2 moves form the triangular stencil, whose planar Voronoi tiles are hexagons. Thus the three planar shapes occur in the same actual lattice, though the 27 offsets do not themselves assert a ternary-tree equivalence.

The [archived square-sum threshold](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/riemann-selberg-square-sum-node-edge-pell-12-16-17-18.md) gives the ends 8 and 9 at Q15. The new sites 16 and 17 extend them via 9+16=8+17=25, both opposite-parity edges. At Q23 the new vertex 23 has exactly two neighbors 2 and 13, one from 25 and one from 36, so it has both an opposite-parity and a same-odd port. The same-odd port requires complementary residues 1 and 3 mod 4. It is invisible if one records only edges with odd-square sums. That is another exact example of a parity read with a marked extra port, not a correspondence between those natural numbers and tournament isomorphism types.

Replay: enumerated all 64 orientations, 38 score vectors, parity fiber counts and the four fixed orientations.
