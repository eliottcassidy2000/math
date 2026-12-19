# Cubic parity: two Voronoi registers, a Petersen star, and the marked deletion deck

Interpret i as a formal cubic generator, not the complex imaginary unit. Write i³=a+bi+ci² with integer coefficients; multiplication by i on the basis (1,i,i²) is C(x,y,z)=(az,x+bz,y+cz). Thus the quoted odd/even words are the coefficient bits (a,b,c) in that order.

## The three cubic lattices

The cube comes from Z³, which every integer C maps into itself. The rhombic dodecahedron comes from the face-centered lattice D={x+y+z even}, and the truncated octahedron from the body-centered lattice B={x≡y≡z mod 2}. Over F₂, write ℓ=(1,1,1) and v=(1,1,1) as row and column, respectively. Then

    C(D)⊆D ⇔ ℓC=ℓ ⇔ a+b+c=1 mod 2 ⇔ 100,010,001,111;
    C(B)⊆B ⇔ Cv in span(v) ⇔ a=1+b=1+c mod 2 ⇔ 100,011.

The nonzero input 111 is annihilated by 011. This is invariant-lattice inclusion, not a Euclidean symmetry or even a bijection. Since det C=a, an invariant lattice is mapped onto itself iff |a|=1. A genuine Euclidean symmetry in these coordinates requires C orthogonal, exactly a=±1,b=c=0 (the first two images are already coordinate unit vectors).

For a direct geometric check, the nearest-vector inequalities for D are |x_i|+|x_j|≤1; the six axial and eight half-corner vertices satisfy every other lattice inequality since its integer normal w obeys |w_i|≤||w||²/2 and Σ|w_i|≤||w||². For B the cell is |x_i|≤1, Σ|x_i|≤3/2 (normals 2e_i and the signed cube diagonals), with vertices the signed permutations of (1,1/2,0). Other even lattice normals obey Σ|w_i|≤||w||²/2; for odd normals write |w_i|=1+2h_i and use the two displayed cell bounds. Thus the dual FCC/BCC shapes are not being inferred just from counts.

Mod 2 the invertible companion words 100,101,110,111 have orders 3,7,7,4 respectively. The first splits as (T+1)(T²+T+1), the next two have irreducible cubic characteristic polynomials, and the last has a single cubic Jordan factor (T+1)³. The other words 000,001,010,011 have eventual periods 1,1,2,3, with tail lengths 3,2,1,1 respectively; 011's surviving plane is not an invertible action on the whole lattice.

## Why 3, 27 and 5 have different jobs

Over Z/m, ask to preserve the sum-zero plane E and the diagonal line L, allowing a noninvertible endomorphism. Since the first two entries of ℓC are 1, plane preservation forces a+b+c=1. Line preservation says b=c=a−1, so the combined condition is exactly 3(a−1)=0 mod m. The integral plane and line span a sublattice of index 3 (sum coordinate divisible by 3); hence they split mod 2, but not mod 3. On the integral plane (u,−u−v,v), half squared length is u²+uv+v², the Eisenstein triangular carrier whose Voronoi cells are hexagons. The square tiling uses its own Gaussian metric, not this reduction.

At m=27 the three common rules have a=1,10,19 and b=c=a−1; their orders are 3,9,9. Indeed for a=1+t, C=P+t·v e₃ᵀ with P the coordinate 3-cycle. At 27, t²=0 and C³=I+tJ, J all ones, giving order 9 for t=9,18. The same proof works at every 3^k with k≥2. On the 27 sites of F₃³ the cyclic permutation has three fixed diagonal sites and eight 3-cycles; this is not a claim about the 27-cell tiling of Euclidean space.

There is a literal 3→5 extension on a different carrier: the three nonzero points of E over F₂ are P¹(F₂); extend scalars to F₄ to get five points in P¹(F₄). The order-three coordinate cycle acts transitively on the old three and fixes the two new points (its two eigenlines). The unordered two-subsets, joined if disjoint, form Petersen. Mark the pair of the two new points: its neighbors are the three pairs of old points, an induced 3+1 star. The six mixed pairs induce a 6-cycle (a mixed pair is disjoint from exactly the two using the other new point and a different old point). This recovers the parent/three-child pattern in a single Petersen neighborhood from scalar extension; it does not identify the Berggren tree with a cubic graph. The degree-two diameter-two Moore graph is C₅, already five vertices; Petersen is the degree-three graph on ten. The shared five labels come from the projective line count 4+1, not a new Fermat-prime test.

On E over F₂ the zero and the orbit of its three nonzero points form a marked tetrahedron. Directing the orbit as a cycle and all three hub edges the same way gives the two C₃-symmetric four-vertex tournaments (converses). Along with the other two classes, which have trivial symmetry, this accounts for the twelve vertex perspectives as 2+2+4+4. The stars in Petersen and in a root’s Berggren chart are unoriented; the cycle on tournament leaves is extra information.

## Which odd/even bit survives a metagraph deletion?

Fix an ordering of tournament labels and let b(T) be its number of backward arcs mod 2. A single arc flip toggles b. The b-value changes under relabeling by the sign of the permutation, so an unlabeled isomorphism class alone does not carry the bit. With order retained in every one-vertex deletion,

    Σ_v b(T−v) = (n−2)b(T) mod 2.

Every backward arc is read n−2 times. Thus for odd n the marked signed deletion deck recovers the bit. For even n, reversing every arc incident to one vertex flips n−1 arcs, changing b, but does not change **any individual** deletion bit: deleting the hub removes every flip; deleting any other vertex leaves n−2 flips. This is a precise odd/even obstruction on the metagraph, not an even/odd claim about the number of unlabeled classes.

The square-sum graph has a different parity read: an edge of odd square sum switches vertex parity and an even-square edge preserves it. The parity of the number of odd-square edges on any path is therefore the endpoint parity change, not a count of routes. Replaying the [archived square-sum port census](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/session211/square-sum-port-bridge/PROOF.md), the unique paths at n=15,16,17 have 7,8,9 odd-square edges; the three paths at 23 have 12,13,12. Thus the odd/even bit at 23 separates one route from two, not all three.

Archive sources reused: [Berggren tetrahedral ports and Petersen face books](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/tetrahedral-face-xor-petersen-pentagon-books.md), [three/five and the plane metric](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/riemann_three_to_five_moore_platonic_hodge_frames_20261210.md), [tournament permutohedron and truncated octahedron](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md), and the square-sum census above. These constructions share marked cyclic symmetries without identifying their graph metrics.

Concurrent cross-checks: [Abel's parity and order-nine witness](https://github.com/eliottcassidy2000/math/blob/a3a89c86044f62012b413c860e1bf08d224bdd2f/research/cubic-parity-voronoi-companion-and-petersen-27-seam.md) uses a different Petersen mark, and [Paley's outdegree-mode quotient](https://github.com/eliottcassidy2000/math/blob/eb3570f9dbe9d02037be65b64482539990cd7097/research/cubic-parity-fcc-tournament-converse-four-state-quotient.md) uses outdegree parity rather than the ordered backward-arc deck here. At 3^k the order-nine component C³=I+tJ is pointwise invisible on E and L, since Jx=0 on E and Jv=3v on L. A unit-sum mixed vector, such as e₁, detects it. No sum of separately fixed vectors in E+L can do so.
