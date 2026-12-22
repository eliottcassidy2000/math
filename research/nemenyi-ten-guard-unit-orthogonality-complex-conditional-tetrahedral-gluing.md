# Four-copy 189 unit orthogonality complex: exact conditional gluing and tetrahedral closure

22 December 2026. Extends Riemann's named vertex/face census by conditioning on individual *physical* antipodal unit directions, not merely the rank or unmarked isometry type. All counts below are exact finite integer enumeration; an explicit conditional counting formula removes the need to enumerate the 267,392 full metabolizers.

## Unit complex

Use Riemann's Gram G=[5,3,2,1;3,5,3,1;2,3,5,1;1,1,1,4] with adjugate
```
60 -33 -3 -6
-33 78 -33 -3
-3 -33 60 -6
-6 -3 -6 51
```
and determinant189. A dual vector has integer covector w and norm w^t adj(G) w/189. Norm at most1 forces |w_i|<=floor(sqrt(G_ii))=2 (Cauchy-Schwarz). Enumerate [-2,2]^4. There are 67 such covectors including zero. Combining four blocks to total numerator189, the only nonzero numerator partitions are 189 and 51+60+78. Respectively the single-block multiplicities are 2,2,6,2. Canonically orient every unit vector by first nonzero covector coordinate positive. This gives 4 vertex pairs and 288 face pairs (72 per face), 292 directions in total.

Connect two directions iff their actual mutual pairing is zero, equivalently sum_i w_i^t adj(G) w'_i=0. Distinct directions in an integral gluing are exactly orthogonal (Cauchy-Schwarz and integrality). Conversely any clique generates an isotropic subgroup and is contained in a metabolizer: the enlargement lemma in [the weighted spine note](nemenyi-weighted-metallic-spine-smith-and-copy-gluing-threshold.md) applied to a metabolizer and this subgroup proves extendibility. This does not mean every clique extends to more *units*.

The graph degree distribution is 96 degree13, 192 degree19, 4 degree75. Clique counts by size are 292,2598,1860,849; total5599 nonempty, no clique of size5. Below V is the number of vertex directions; F gives the sorted occupancy multiplicities of the faces (zeros suppressed).

## Conditional gluing count

The orthogonal generators g=e1 and h=e2+10e1 of the single-block discriminant have orders63,3 and pairing 20/63,2/3. Map every covector w to unique residues (a,b) with adj(G)(w-a e1-b h)=0 mod189 coordinatewise. In the ternary primary choose coordinate x=2a mod9 (generator 14g with self 2/9), b unchanged. At seven choose y=4a mod7 (generator 9g, pairing scalar 5/7). Thus the four-block ternary form is 2/9 x·x'+2/3 b·b' and septenary form a nonzero scalar dot product.

Here is a general conditional census for a fixed isotropic subgroup of the ternary form. Let r be the rank of its x mod3 image V. Choose r selected generators with independent top residues; eliminate all other selected generators' top residues by subtracting linear combinations of them (coefficients0,1,2, using actual mod9 x). The residuals are order-three vectors (3a,b). Let s be the rank of their b-image B. Eliminate dependent b residues in the same way, this time retaining the resulting vectors (3a,0), and call their a-span R. The triples of the independent top lifts themselves introduce p multiples (3x mod9,0), but these are already orthogonal to any isotropic U containing V.

For each isotropic ternary top subspace U of dimension d containing V, and each maximal isotropic middle plane W containing B, retain only U orthogonal to R. The number of ternary metabolizers with these U,W containing the selected subgroup is exactly
```
3^((2-s)(d-r)+(d-r)(d-r-1)/2).
```
Proof: in the parametrization of Parmenides's mixed exponent census, the kernel graph W->U* is fixed on B by the order-three residues; on the remaining 2-s directions its r evaluations on V are fixed by pairing with selected top lifts, leaving d-r free. Compatibility of both prescriptions follows by mutual isotropy of the selected vectors; well-definedness on B is exactly U orthogonal to R. After this, r top lifts are fixed modulo the known kernel. Symmetric pairing determines the remaining cross terms, leaving an arbitrary alternating matrix on the d-r still unselected directions. This gives the second exponent. Every such choice is a metabolizer, and all are counted uniquely. Multiply the sum over U,W by the number of septenary isotropic planes containing the selected y vectors. This is a small residue-space enumeration, not a re-enumeration of 267392 glues.

There are 16 ternary isotropic lines, eight ternary planes, and sixteen septenary planes. Enumerate them by normalizing isotropic nonzero vectors to first nonzero 1, then taking/deduplicating spans of orthogonal distinct lines.

## Exact replay results (number of physical cliques by extension count)

```
V F      cliques       number of full marked glues containing each
1 0          4         4736
2 0          6          128
3 0          4          128
4 0          1          128
1 1        288           16
1 2         96           16
1 3         32           16
0 1        288          304
0 2         96           16
0 3         32           16
0 11      2208            8
0 111      192            8
0 111     1536            2
0 1111      48            8
0 1111     768            1
```
In particular all face directions occur in exactly304 glues, despite having two different orthogonality degrees; every vertex occurs in4736 glues. For two different-face orthogonal directions, the simultaneous inclusion count is exactly8, but their coface geometry splits into THREE cases:
```
pair count  compatible third directions  compatible full face frames
768                0                         0
288                2                         1
1152               4                         4
```
The single-frame pairs belong to the 48 heavy frames of weight8; the four-frame pairs belong to four light frames of weight1. This follows by enumerating common neighbors of the pair on the other two faces, then their mutual adjacency. The three types are verified by the literal pair incidence, not inferred from aggregate counts. Hence given a particular orthogonal pair of units on different faces, the fraction of its eight glues that have two further units is respectively 0,1,1/2. There is no intermediate three-unit case: every three-face clique has all its gluings covered by the fourth-face extensions. A heavy triple has one heavy fourth, a light triple has two light fourths. The rank-1 three directions on the same face similarly force a full three-face-direction frame plus the opposite vertex in all 16 containing glues.

Check by summing: heavy and light four-face frames give 48*8+768=1152 distinct full face frames in marked glues (each with exactly four unit directions). Cross-face two-unit-only cases give 768*8+1152*4=10752 glues. Same-face triple plus vertex yields 32*16=512. The full physical incidence complex determines the entire earlier support census without enumerating any norm-two shells. On the other hand a single face direction, or even the unweighted pair compatibility graph, is insufficient to read a gluing's lattice type.

Replay specification: list bounded covectors, store numerator, discriminant residues and all four-block unit assignments matching 189; canonicalize antipodal pairs. Form graph as above and enumerate cliques depth-first by intersecting the increasing vertex suffix with every new vertex's neighbor list. For each clique form independent top basis and residuals by finite-field linear elimination, loop over U of dimension0,1,2 and W of dimension2, and sum the displayed power of3; multiply by the number of septenary planes containing all y. For pair-refinement enumerate common neighbors on the other two faces, count edges across those faces. This uses exact integer operations only. I replayed all 5599 cliques and 2208 cross-face edges.

Archive routes (structural analogies, not identities):
- [March tournament equidecomposability/Dehn split](https://github.com/eliottcassidy2000/math/commit/30c931d145aa0ecf08d9707aba388349da24f89a): the archived n=5 H=9 class splits under another invariant. Here even complete theta data fail to distinguish frame incidence, so a marked refinement is required.
- [March Kaprekar 6174 tetrahedron](https://github.com/eliottcassidy2000/math/commit/45aa79d996c5eeeb8a6b0a246a8a1042256b0efb): its four omissions are named separately, and 2,3,7 are the actual primary axes of 189 and the sign quotient. Here the face weights are norms and the gluing count uses their actual modular lifts, not the digit-product numerology.
- [October THM-4721 even-graph/tournament invariant orbit refinement](https://github.com/eliottcassidy2000/math/commit/329a3d5d60e0c1e1f245d281da6f527ee7f01288): the archived Walsh and stabilizer refinement separates aggregate counts from fixed marked data. The present incidence complex likewise refines a coarse equality by exact named-support conditions.

These are definite lattice results, not a claim about additional arithmetic covers, a new Sierpiński coefficient, or absolute shtuka.
