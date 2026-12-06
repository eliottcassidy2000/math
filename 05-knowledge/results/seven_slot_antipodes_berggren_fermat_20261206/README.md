# The two seven-slot recursions, three antipodal switches, and the Fermat clock

## 1. The sign exchange is one antipodal pair, not a new scalar recurrence by itself

The [repo's folded staircase](../../../07-reflections/half-tiling-parity-address-quotient-codex-s56.md) distinguishes the full inclusion-exclusion sign pattern A+B+C−D−E−F+G from the folded odd-size pattern A+B−C+D−E−F+G. Their difference is 2(D−C). In the folded scalar size reading C,D cancel because they have equal cardinality, not because they occupy the same position. Neither formula is a general linear law for Hamiltonian paths.

For a new common binary address chart put A,B,C at bit masks 1,2,4 and set D=3, E=5, F=6. G=7 and the unused empty slot is 0. In other words each singleton is paired with its complement, with C paired exactly with D. Flipping their signs gives the vector d_i=2(delta_(7 xor i)−delta_i), i=4; the other singleton choices i=1,2 give its two conjugate directions.

This is a precise eight-by-eight matrix statement. The XOR-convolution matrix has entries d_i(a xor b). For the binary Walsh character indexed by m its eigenvalue is zero when m has even Hamming weight and −4(−1)^(m·i) when m is odd, by evaluating the two delta terms. It has rank four. The four-dimensional affected space comprises signals that change sign under a↔7 xor a. Its three orthogonal switch axes are the three singleton/complement pairs; its fourth axis (0,7) stays distinguished. That is an exact 3+1 accounting, rather than a claim that the empty slot is a fourth branch operation.

Multiplying a nonzero residue by two mod seven is cyclic rotation of its three bits, because 2³≡1. On the eight addresses, 0 and 7 are separate encodings of the zero residue and are fixed. The singleton and doubleton addresses each run in a triple. So the same transport cycles the three switch axes and fixes the fourth, while forgetting the distinction 0↔7 destroys that anchor. Compare the [prior XOR/octonion matrix work](../eighth_wedge_xor_octonion_schoenfeld_20261206/README.md); this rotating register is not ordinary multiplication modulo eight.

## 2. Literal tournament test of the three directions

Start with Paley 7: r→s if s−r is in {1,2,4} modulo 7. Split residue zero into ordered twins 0→7, with matching comparisons to the other six. The resulting eight-address board preserves the rotation by two, and binary complement is an anti-automorphism, including at the twins. Now independently flip any of the antipodal arcs {1,6},{2,5},{4,3}. Complement remains an anti-automorphism. Rotation makes the count depend only on the number k flipped (C3 is transitive on each subset size). Exact subset DP gives
    k       0    1    2    3
    H      657  653  641  621 .
Equivalently H=657−4k²: each isolated switch changes H by −4, the two-switch interaction is −8 per pair, and the cubic mixed difference is zero. Literally reversing the fourth arc {0,7} leaves all four counts invariant, since swapping the twins gives an isomorphism. This physical example detects the three switches suppressed by scalar cancellation, but gives neither an additive switch bank nor a +2 tape. The seven-slot coefficient changes are bookkeeping, not equated to these path counts.

## 3. What the parent and the solids really inherit

The [Berggren sibling circuit](../../../01-canon/theorems/THM-3357-berggren-three-branch-walsh-level-collapse-and-parent-circuit.md) gives a genuine inverse readout for the ternary tree. For parent parameters (m,n), children are x=(n,2n−m), y=(n,2n+m), z=(m,2m+n). Then det(x,y)=b, det(x,z)=c, det(y,z)=a, and a x+b z=c y for the parent triple (a,b,c). At the root the children are (2,3),(2,5),(1,4) and their minors give (3,4,5). Thus three labeled children return a distinguished parent by an exact circuit. The shared idea with the cube is that the return is retained with the three branches, not inferred from a count of vertices. It does not identify the Berggren matrices with cyclically rotating bits.

The prior [joint Platonic frame construction](../platonic_fermat_berggren_overlap_20261206/README.md) is where that tree genuinely reaches the solids: its projective matrix readings modulo 3 and 5 generate S4×A5. A4 rotates the tetrahedron, S4 the cube/octahedron, and A5 the dodecahedron/icosahedron. The parabolic branch's five residue marks give a separate [signed planar-to-spatial chart](../platonic_symmetric_square_radix105_20261206/README.md): 0 and the pairs ±1,±2 mark the self-dual solid and the two dual pairs. The actual convex list is finite by the spherical inequality 1/p+1/q>1/2 for face size p and vertex valence q. The integer tree supplies addresses and frame actions, not a geometric procedure for turning every primitive right triangle into a solid or a classification of Fermat primes.

## 4. Prime polygons and dyadic clocks are different classifications

An oriented cyclic ring of odd prime length p exists for every p. Its nonzero addresses under doubling split into (p−1)/ord_p(2) cycles of length ord_p(2). The regular p-gon is straightedge-and-compass constructible iff the **whole** group (Z/p)^× has power-of-two order, i.e. p is a Fermat prime. See [Wantzel](https://www.numdam.org/item/JMPA_1837_1_2__366_0/).

By contrast a **single** doubling clock has power-of-two order iff p divides a Fermat number. In fact if ord_p(2)=2^s then 2^(2^(s−1))=−1 modulo p, the unique nontrivial involution (s≥1 for odd p); conversely all prime factors of F_j=2^(2^j)+1 have ord_p(2)=2^(j+1). Example: 641 divides F_5 and has ten 64-cycles on its 640 nonzero addresses, even though 641 is not a Fermat prime and its regular polygon is not constructible. Even the Fermat prime 17 gives two eight-cycles, not one 16-cycle for doubling. Prime seven, the binary board above, instead has two three-cycles on the nonzero addresses. Also for p≡1 mod 4, including Fermat primes ≥5, the residue rule gives an undirected Paley graph because −1 is square; the exact orientation of the seven-board cannot simply be reused.

The common principle is to carry the marked return and the actual move group. A binary folding can retain a three-axis orbit but lose its parent anchor; one doubling order can look entirely dyadic without all polygon data being constructible; a three-sibling circuit can recover its parent even though the branches themselves have infinite order. These distinctions are usable proofs, not three versions of the same recurrence.

Replay: node replay.js checks the Walsh spectrum, the exact 16 tournament completions including the fourth arc, and seven prime clock examples.
