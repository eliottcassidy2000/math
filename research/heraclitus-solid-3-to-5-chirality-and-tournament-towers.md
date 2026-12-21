# A 3→5 duality register from the cubic lattice to tournament towers

## The three geometric addresses and the two different cuts

Write D = {x in Z³ : x₁+x₂+x₃ even}, h = (1,1,1)/2. The simple cubic lattice Z³ is the middle of D ⊂ Z³ ⊂ D* = Z³ + Zh. Their Voronoi cells are respectively the rhombic dodecahedron, cube, and truncated octahedron, in that order along the inclusions. The quotient D*/D is cyclic of order four: 2h is an odd-sum integral point, 4h lies in D, and both intermediate indices are two.

This recovers the center types of the FCC tetrahedral–octahedral honeycomb. The octahedron at e₁ has vertices e₁ ± eᵢ, i=1,2,3, in D; the tetrahedron at h has the even-sum vertices of [0,1]³, and the one at −h is its reflection. The circumspheres are empty of other D points (by rounding coordinates). Translations by D give centers in the three nonzero cosets 2h,+h,−h. The same three cosets read the six axial vertices and the two parity tetrahedra on the eight cube corners of the D Voronoi cell. Equivalently, that cell has inequalities |xᵢ|+|xⱼ|≤1, giving the six axial vertices ±eᵢ and eight points (±1,±1,±1)/2. See [Koca et al. on the A₃ cell](https://www.mdpi.com/2073-8994/11/9/1082) and the archive's [FCC/BCC Pollock norm chart](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/gauss-pollock-fcc-bcc-tetrahedral-window.md).

Do not identify those Delaunay cells with the cut pieces themselves. In the [27/125 cube partition](https://github.com/eliottcassidy2000/math/blob/4b8829c7ab907736284585acb54ac63bf0a38d65/research/nemenyi-moore-27-125-ramified-split-pollock-addresses.md), the boundaries are x+y+z = n−1, 2(n−1). The [middle sheet](https://github.com/eliottcassidy2000/math/blob/8399d0798dddf29368187c2aecc3f07d24e69a0e/research/hardy-27-125-pollock-corner-petersen-fold.md) is an octahedral cut in FCC coordinates, not a rhombic-dodecahedral cell. The common structure is a fixed middle and swapped caps under central inversion.

## Two independent bits and an obstruction to adding them by a carry

For a signed coordinate permutation g, let s be the product of the three coordinate signs and let p be the parity sign of the coordinate permutation. On ±h mod D, g acts by s: every minus sign changes the integer correction by one modulo two. On a tetrahedron with an orientation mark, the ambient orientation sign changes by det(g)=sp. Thus one can label the four oriented tetrahedra by (t,η), where t is the cap sign and η is orientation sign times t. The two actions are independently t ↦ st and η ↦ pη. The octahedral label is not oriented. This is the five-element action of C₂×C₂ with one fixed point and one regular four-point orbit. Central inversion exchanges the signs t inside each η family. Its quotient has three points, one singleton and two converse pairs. Forgetting η instead gives a different three-point object: the original three geometric addresses. The two forgetful maps are not the same.

The archive's [cubic parity laws](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/riemann-cubic-parity-petersen-odd-even-metagraph.md) see only s on the order-four address. Here the extra bit p is not a deeper digit of a cyclic clock. Indeed, in any abelian two-sheet lift onto C₄, with duality given by group inversion, a fixed lift of the octahedral class 2 exists iff the extension splits. If y lifts 1, the preimages of 2 are 2y+k, with 2k=0 in the order-two kernel. Such a preimage is fixed iff 4y=0, exactly the condition that y supplies a section C₄→G. Thus C₈ fails, while C₄×C₂ works: keep just (2,0) over the middle and both lifts over each odd class. The cyclic translation itself cannot act equivariantly on this selected five-point set, because its neighboring fibers have unequal sizes. This is a test on the marked register, not a restriction on arbitrary automorphism towers.

There is also an exact obstruction to reading the extra bit directly from the unmarked Pollock lattice points. A chirality sign transforming by coordinate-permutation parity is possible only on triples with distinct coordinates: a repeated coordinate gives a fixed odd transposition. Conversely the sign of the sorting permutation works on distinct triples. In the lower cap x+y+z≤n−2, the increasing triples are counted by partitions of an integer ≤n−5 into at most three parts, by subtracting (0,1,2). Hence at n=3 there are no such points, and at n=5 the six permutations of (0,1,2) give a sharp 3+3 on each cap, with fourteen unlabelable points per cap. The five-label lift therefore uses an actual orientation mark, not a claim that every old lattice point already has a handedness.

## A minimal tournament realization by switching arcs

On vertices 0,…,4, let R have arcs i→j when j−i is 1 or 2 mod 5. Reverse 0→1 and 0→2 to obtain A, then reverse 3→4 to obtain B. Write * for arc converse. The five isomorphism classes B*, A*, R, A, B form a path of these chosen switches, where the two inside steps each use two arcs, and the outside steps use one each. The central R is self-converse via i↦−i. The other four are different by their ordered strong-component sizes: A=(4,1), A*=(1,4), B=(3,1,1), B*=(1,1,3), listed in source-to-sink order. R is strongly connected.

Their groups are Aut(R)=C₅, Aut(A)=Aut(A*)=1, Aut(B)=Aut(B*)=C₃. For R, fixing 0 fixes both vertices in each internally directed two-vertex neighborhood. For A, each of the two score classes of the strong four-vertex component is internally directed and has size two. For B the only freedom is rotation of the triangle. A tournament and its converse on the same named vertices have literally the same permutation automorphism group, not merely isomorphic groups. Thus this realization has *exactly* the three converse orbits at the first group read, and the further ordinary Aut-group orders are:
    
    middle:  5, 4, 2, 1, 1, ...
    A pair:  1, 1, 1, 1, 1, ...
    B pair:  3, 2, 1, 1, 1, ...

These are abstract group-type iterates, not canonical inner-embedding tower lengths. In particular no later group-only rung can recover the sign lost at the first rung, even if we keep the permutation representation of the input group. If the central reversal is retained instead, signed automorphisms of R give D₁₀ (order ten), not C₅. The non-self-converse caps have no reversing bijections within one class; their reversals go to the other member. Minimal order is five: on four vertices the only non-self-converse pair consists of the directed triangle with a source or with a sink. The transitive tournament and the unique strongly connected four-vertex type are self-converse; smaller tournaments are all self-converse. This is a selected family, not the full five-vertex metagraph.

### Reproduction

For each of R,A,A*,B,B*, read the upper triangle in order (01,02,03,04,12,13,14,23,24,34), with 1 for increasing-label arcs. Enumerating all 120 labelings gives minima, automorphism counts, and reversal counts:

    R    0011001000   5  5
    A    0000001000   1  0
    A*   0001000001   1  0
    B    0000000010   3  0
    B*   0001000011   3  0

The archive's stronger [Petersen seam](https://github.com/eliottcassidy2000/math/blob/8399d0798dddf29368187c2aecc3f07d24e69a0e/research/hardy-27-125-pollock-corner-petersen-fold.md) gives another place to use the distinction: the face/interior complement exchanges two shores, while coordinate/chamber orientation is extra data. The five-tournament construction realizes the same involution and information loss, not an identification of that Desargues cover, a Moore-57 graph, or Pollock representability.
