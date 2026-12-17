# Twenty-four: two-axis Mondrian compression and mechanisms that actually force 24

## The 24-tile calculation

Use [Slaughter's equal-area 24-rectangle support](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) (16128 by 13200, area 8870400 per tile) and [Gauss's clipped cut-graph theorem and read table](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md). This gives a short independent rank certificate for the **clean** column of that table, in the same fixed-boundary, fixed-contact, nearby error model. It is not a minimality theorem for the number of tiles.

On the width graph identify the two fixed terminals and contract each tile whose height is greater than E. On the height graph do the same with width instead of height. Labels are common; loops are allowed, and ranks count edges in a spanning forest. By Gauss's criterion a clean bank spans both graphic matroids.

**Common forest lemma.** If the graphic ranks are rX and rY, and ν is the largest size of an edge set which is a forest on both axes, the exact minimum number of tile reads is rX+rY−ν. A simultaneous spanning bank contains an X-basis and a Y-basis, whose intersection is common independent. Conversely a largest common forest extends separately to each basis, and the two extensions cannot share an extra label. This proof works for any pair of matroids. Weighted costs instead admit the complementary weighted-common-independence formulation in the duals; packing disjoint spanning trees is not the erasure version, since even a triangle survives one erasure but does not pack two trees.

| Cap E | rX | rY | ν | Optimum | One common forest |
|---:|---:|---:|---:|---:|---|
| 3465 | 0 | 1 | 0 | 1 | ∅ |
| 3960 | 1 | 1 | 0 | 2 | ∅ |
| 4200 | 1 | 2 | 1 | 2 | 19 |
| 4608 | 2 | 2 | 2 | 2 | 12, 19 |
| 4620 | 3 | 2 | 2 | 3 | 12, 15 |
| 4800 | 4 | 2 | 2 | 4 | 8, 12 |
| 4950 | 5 | 2 | 2 | 5 | 8, 12 |
| 5040 | 5 | 3 | 2 | 6 | 8, 12 |
| 5280 | 6 | 3 | 2 | 7 | 8, 12 |
| 5376 | 6 | 4 | 3 | 7 | 8, 12, 15 |
| 5600 | 7 | 4 | 3 | 8 | 6, 12, 15 |
| 5632 | 8 | 4 | 4 | 8 | 6, 12, 14, 15 |
| 5760 | 9 | 4 | 4 | 9 | 6, 10, 14, 15 |
| 5775 | 9 | 5 | 5 | 9 | 6, 10, 11, 14, 15 |

Let J be the labels nonloops on both axes. Ten rows have upper bound ν≤min(rX(J),rY(J)) equal to the displayed forest. The same partition certifies all four exceptions: S={12,18,22} is a parallel class in the clipped width graph (rank one); in the clipped height graph J minus S has rank one at 5040 and 5280, and rank two at 5376 and 5600. Thus every common forest uses at most one inside S and at most one or two outside S. In particular, the separate rank counts overstate the overlap by one at each of those four breakpoints. This is a genuine shared-label obstruction, not an area or determinant discrepancy.

### Exact replay

Tile labels are these arrays indexed from 1.
```text
X=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]]
Y=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]]
```
For each cap seed independent union-finds for the two axes; union extrema on each axis, then union the endpoints of an edge whenever the difference of its endpoints on the *other* axis exceeds E. Replace endpoints with representatives. Compute any set's rank by counting the successful unions on its clipped endpoints using a fresh union-find, including all labels for the full ranks. In label order, keep a tile if its addition increases both ranks. This produces each forest in the table. For the four exceptional rows, count unions only on S in X and J minus S in Y to get the matching upper bound. Neither a layout search nor cut enumeration is needed.

## A mechanism-first atlas for 24

* **Tournament labels and cube symmetry: a literal common group.** Either the four labels of a tournament or the four body diagonals of a cube carry S4, of order 4!=24. On the cube the signed permutation matrices of determinant 1 give 3!·2² rotations; the action on the body diagonals is faithful, hence gives the same S4. For a four-vertex tournament the transitive and strongly connected isotypes each have trivial automorphism group, while a directed triangle plus a source or sink has three rotations. Orbit–stabilizer accounts for all 64 labelled orientations as 24+24+8+8. Thus 24 really is the orbit size **only** when the stabilizer is trivial. It does not follow that the 24 physical tiles of Slaughter's layout are one symmetry orbit.
* **Quaternionic gluing and the 24-cell: a literal common set.** The unit Hurwitz quaternions are the eight signed coordinate units and the sixteen (±1±i±j±k)/2. In the integer coset norm one forces a single signed coordinate; in the half-integer coset each coordinate has minimal absolute value 1/2. These same 24 points are vertices of the regular 24-cell and form the binary tetrahedral group under quaternion multiplication. Its unit-conjugation action gives the tetrahedral rotation group after quotient by {±1}, so 24 there is a double cover of 12, not the cube-rotation S4. The octahedral twofold cover instead has order 48.
* **Congruence: exactly the universal square period on units.** The largest m for which every unit in Z/mZ squares to 1 is 24, in the strong sense that the allowed m are precisely divisors of 24. For odd p≥5, at most two nonzero residues can square to 1; mod 9 the unit 2 fails; mod 16 the unit 3 fails. Conversely every odd square is 1 mod 8, and every nonzero mod-3 square is 1. CRT assembles the local limits. This is an exact 2-primary/3-primary gluing law for the older octal wedge, not an explanation of the number of tiles.
* **Finite field symmetries.** SL2(F3) has 8 choices for its first column and 3 for the second making determinant 1. On the four lines of F3² the full projective group PGL2(F3) is S4: a projectivity fixing three points is trivial and the group has order 24. The SL2(F3) projective image has order 12 because ±I act identically. Same order, different action: SL2(F3) has only one nonidentity involution (a determinant-one involution in odd characteristic diagonalizes with both eigenvalues −1), unlike S4. This separates the double-cover and relabelling mechanisms.
* **Modular forms and Ramanujan: a phase, not a tile count.** For q=e^{2πiτ}, η(τ)=q^{1/24}∏(1−qⁿ), so one positive turn τ→τ+1 changes the prefactor by a primitive 24th root. Exactly the 24th power first removes that T-phase, yielding Δ=q∏(1−qⁿ)^24. Removing T-phase alone does not prove the other modular transformation. See [NIST DLMF §23.18](https://dlmf.nist.gov/23.18).
* **Discrete calculus and polytopes: the permutation count reappears as a denominator.** Triangular and tetrahedral numbers are the degree-two and degree-three binomial polynomials; the next simplex count has leading coefficient 1/24. The fourth forward difference is 24 on a monic quartic and 0 on smaller degrees, since only terms hitting all four marked slots survive, in 4! orders. Equivalently the unit 4-cube is the disjoint-interior union of 24 order simplices. This is the same relabelling mechanism as S4, not the eta phase. A different geometric 24 counts the coordinate two-faces of the 4-cube: choose two free coordinates and fix the other two, yielding 6·4.
* **Algebraic surfaces.** A complex K3 surface has χ(O)=2 (trivial canonical bundle and h¹(O)=0). Noether's formula gives c₂=12χ(O)−c₁²=24, hence topological Euler characteristic 24. The 24 nodal fibers of a generic elliptic K3 over the sphere account for that same 24: smooth elliptic fibers have Euler characteristic 0 and nodal fibers have 1. This is an actual geometric transfer, not evidence that dimension four by itself forces 24.

Three cross-archive operators to carry forward: [bipolar plane contact gluing](https://github.com/eliottcassidy2000/math/blob/76b35c699018fb66a38fe9a083a55011923c55a/research/mondrian-plane-contact-dual-slice-and-log-pythagorean-stability.md) says why the two axes are dual but keeps the edge-label identifications; [two-contact Hall shadow pruning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/erdos-151/two-contact-shadow-pruning-bmatching.md) suggests small explicit rank separators instead of an opaque count; [finite entropy Pythagoras](https://github.com/eliottcassidy2000/math/blob/8b718b947c8e1621bec0de0dd96534289eea1c44/research/mondrian-finite-entropy-pythagoras.md) keeps the joint geometric budget when one begins to move both axes. The useful common move is to keep a labelled comparison until both local tests have consumed it; separately optimal summaries need not preserve their overlap.
