# Three to five: signed returns, Moore geometry, and the marked level-11 comparison

The exact chain is a **three-state shortcut cycle → a five-state raw
cycle → degree-two Moore C5 → degree-three Moore Petersen**. The
first arrow restores skipped vertices of an arithmetic cycle; the
second keeps only its underlying graph; the third is a marked
geometric completion, not an extension of the Collatz dynamics.
There is also a literal common *integral golden operator* in the
formal Hodge-frame calculation and the C5 graph. The actual
local-to-global comparison does **not** identify their frames.

## 1. The two requested triples have typed roles

In the [signed six stencil](four_vertex_pentagon_quartet_atlas_20261206/SIGNED-SIX.md),
the offset list `(-1,5,-7)` at source 5 gives raw outputs
`(14,20,8)`, odd landings `(7,5,1)), and valuations
`(1,2,3)`. Indeed `3·5+(-1+6j)=3(5+2j)-1` for
the three control sites j=0,1,−1. Thus the controls are the
same minus rule at sites 5,7,3. The offset list is not itself
an orbit.

In the raw minus map, an odd step is x↦3x−1 and an even
step is x↦x/2. In the shortcut convention an odd step also
absorbs its first division by two. Consequently:
```
shortcut: 5 → 7 → 10 → 5          (three states)
raw:      5 → 14 → 7 → 20 → 10 → 5 (five states)
odd-only: 5 → 7 → 5                (valuations 1,2)
```
In the [archived sign-specific audit](collatz_mod6_20260922_w6_sign_specific_probes_audit.out),
the record `(L,B,K)=(2,-5,3)` means two odd legs,
carry −5, and K=3 total halvings: `2³·5=3²·5−5`.
Rooting at 7 exchanges the valuation order and gives
`(2,-7,3)`. The ordered affine matrix products have
identical diagonal (9,8) but carry −5 or −7; their
additive commutator is nonzero of rank one. For any negative
odd offset b, the same word gives the forced odd two-cycle
`−5b→−7b→−5b` and carries `5b,7b`. Compare
the one-leg fixed control `(1,-1,1)` in the same audit.
None of these establishes a general Collatz claim.

There is a second, independent exact bridge using both
planar metrics. On the A2 triangular lattice of triples
with sum zero, use `(u,-u-v,v)`; its half squared norm
is `u²+uv+v²`, and the Voronoi tiling is hexagonal.
In a **separate square metric** the similarity
`(u,v)↦(x,y)=(u−v,u+v)` rotates by π/4 and scales by
√2, onto the index-two checkerboard `x≡y mod 2`.
Reflect y about x to get `B=(x,y,2x−y)`.
The equality of squared increments is exactly
`(y−x)(y+5x)=0`; its nonconstant line is `2v=3u).
The primitive positive ends (2,3) give the centered
`(2,-5,3)`, and the reflected addresses
`(-1,5,-7)` have squares `1,25,49`.
Thus the same written input is a centered lattice point here
and a carry record above. These are two typed realizations.

The [signed-square hinge](marked_24_fork_aliquot_and_signed_hinge_20261207/README.md)
and [four-vertex stencil](four_vertex_prime_stencil_and_signed_cycle_20261209/README.md)
give further independent controls: the signed order
`-7,5,-1` is the numerator itinerary of `t²−29/16`
at denominator 4; the tournament coefficients instead
complete `(-1,5,-7)` by a fourth entry +3.
If that stencil is B(z) and the centered quadratic
is A(z)=2−5z+3z², then
`B=(z−1)A+(z−1)²`. This is an exact degree 2→3
and vanishing-order 1→2 move; the extra divided-difference
term is not a fourth orbit state or by itself a Moore edge.

## 2. Flat flags, spherical closure, and the five marked cubes

A right flag in a regular {p,q} tiling has angles
`π/2, π/p, π/q`. Zero excess gives exactly the
triangular, square, and hexagonal plane tilings
`{3,6},{4,4},{6,3}`. For positive excess, at least one
of p,q is 3 and its partner is 3,4,5. On the cubic rail
this is `{3,3},{4,3},{5,3}`, obtained by shortening
the flat hexagonal rail's face size; duality completes
the five Platonic types, with orbit sizes 1+2+2.
This is a curvature proof, not an embedding of the
flat tilings into the sphere.

Here is a concrete spherical realization of the graph handoff.
In standard dodecahedral coordinates use the eight vertices
`(±1,±1,±1)` and the twelve cyclic placements of
`(0,±φ⁻¹,±φ)`, with φ the golden ratio. The orbit
of the obvious inscribed cube under the 60 rotations has
five cubes: its stabilizer contains the 12 even-coordinate
and even-sign symmetries, and its order divides both 60
and 24. Each dodecahedral vertex belongs to two of these
cubes. Antipodal vertex pairs are therefore marked by
duads of cubes. Rotation acts faithfully by A5 on the
five cubes (simplicity, and the action is nontrivial),
and is transitive on duads, so the ten antipodal pairs
give each duad exactly once. Adjacent dodecahedral
vertices share no cube: their edge length is 2/φ, less
than the distance 2 between distinct cube vertices.
Rotational transitivity on pairs of disjoint duads now
gives precisely the Petersen graph KG(5,2) on the
antipodal quotient, in accord with
[Zaslavsky's signed Petersen cover](https://people.math.binghamton.edu/zaslav/Tpapers/petersen.pdf#page=40).
Five **cube labels** thus give five omission colors on
Petersen edges; they are not the six pairs of opposite faces.
The same spherical carrier contains the five types:
D and its polar icosahedron; each inscribed cube and its
polar octahedron; and either alternating tetrahedron of
the cube. This does not canonically identify individual
cubes with the five Platonic types.

Concretely, the consecutive duads on a cyclic order of
the five cube labels form a Petersen pentagon (disjointness
steps by two); the five other duads form the other
pentagon and a matching connects them. So the raw five-cycle
can be marked as one rail. This gives precisely the
[archived Moore two-sheet completion](second_orientation_petersen_65_20261209/README.md),
whose rooted model is three branches and a twisted
six-cycle on the pins. It explains 2→3 without giving
a new Collatz arrow. The [65 rehearsal](second_orientation_petersen_65_20261209/README.md#3-65-rehearses-the-split-fermat-adds-a-synchronized-clock)
provides a separate arithmetic transport:
`(16,63,65)` and `(33,56,65)` are two orientations
with the same hypotenuse, not a second set of Collatz states.

## 3. Keep both face marks, not just the same Petersen graph

On the labeled Petersen graph, form the turn graph of
pentagons, joining two if they share a length-two path.
Each turn lies in two pentagons: root the Moore tree at the
middle vertex, and its two first branches are joined across
the pins by one matching of size two. There are 30 turns,
so exactly twelve pentagons by double counting.
Distinct pentagons share at most one turn, since two
shared turns give at least a three-edge common path, whose
length-two completion is unique by girth five. An
antipodal spherical atlas gives six projective facial
pentagons and exactly one facial polygon per turn.
Consequently the turn graph is the connected five-regular
bipartite crown on 6+6 vertices. The face choice is one
side or the other, proving this directly from corners.

A transposition of two cube labels exchanges the two
atlases. For example, the transposition of the two root
symbols in the rooted model fixes a turn through two
branches at the root and exchanges its two completions:
the completions use opposite choices of sheets on a pair
of pins. Since such a transposition switches the
bipartition, the original deck swap alone is not the
Platonic 1+2+2 involution. Adding the independent
branch-symbol transposition preserves the selected
atlas and acts as a double transposition on the five
intrinsic stars. This accounts for exactly what the
second mark repairs.

The two atlases give distinct orientable-double
characters α,β from their projective planes, as elements
of `H¹(Petersen,F₂)`. Each is zero on its six face
pentagons and one on the other six: a nonface pentagon
cannot lift to a pentagon upstairs in the dodecahedron,
whose twelve 5-cycles are exactly its faces. One check
uses G(10,2): a mixed 5-cycle has two spokes and rail
lengths 1 and 2, giving ten cycles, and the two inner
pentagons complete them. Petersen pentagons span the
cycle space because the six edges outside a rooted
radius-two Moore tree each close a fundamental pentagon.
Thus α+β is exactly length parity. The pair gives a
connected 40-vertex double-double cover. Each of the
six faces of either atlas lifts to two decagons;
filling them gives an orientable surface with
`V−E+F=40−60+12=-8`, of genus five. Equivalently
it is a double of the spherical atlas branched at all
twelve face centers. This is an exact example where two
separately isomorphic covers do not specify their joint
marked object.

## 4. The level-11 pair and the integral golden handoff

For `E:y²+y=x³−x²`, the discriminant is −11 and
`j=-4096/11`, so E is non-CM. At any good prime the
Hodge line H is not fixed by crystalline Frobenius:
supersingular slopes 1/2 exclude a Q_p eigenline;
at an ordinary prime the slope-zero line cannot be H
by weak admissibility. If H were the slope-one line,
the filtered module would split, hence so would the
rational local representation. Serre's ordinary
nonsplitting theorem for non-CM elliptic curves excludes
this; in Serre–Tate terms rational splitting corresponds
to a quasi-canonical lift, not necessarily a literal
canonical lift. See [Serre, chapter IV, appendix A.2.4](https://www.math.mcgill.ca/darmon/courses/18-19/gs/serre-mcgill.pdf#page=189)
and [Katz–Mazur, §8.9](https://math.bu.edu/people/jsweinst/AWS/Files/KatzMazurArithmeticModuli.pdf#page=136).

In the *individual* Hodge–Frobenius frame (v,φv) the
companion matrix is `A_p=[[0,-p],[1,a_p]]`; the frame
is unique up to a common scalar. For p=2,3,5 direct
point counts are all 5, so a_p=−2,−1,1. With an
**external formal identification of the coordinate frames**,
```
K=[A₂,A₃]_add=[[1,−4],[−1,−1]],  det K=−5, K²=5I,
A₅=3A₃−2A₂,                       [A₃,A₅]_add=2K.
```
In particular `(det A₂,det K,det A₃)=(2,-5,3)`
exactly. The bracket of the two Collatz affine legs,
however, has determinant zero. The readouts coincide
without the underlying pairs being conjugate.

There is a stronger, exact operator bridge. On the
index-two sublattice `Λ={(x,y):x even}`, precisely the
vectors for which `(K−I)(x,y)` is even, the operator
`U=(K−I)/2` is integral with matrix
`[[0,−1],[−1,−1]]` in coordinates (x/2,y).
For C5 mark vertex 0. On the radial, sum-zero lattice,
use the two values (x,y) on distance-one and distance-two
pairs, with root value −2x−2y. Its adjacency is
`C=[[-2,−1],[1,1]]`. The unimodular matrix
`P=[[1,2],[0,−1]]` satisfies `CP=PU`.
Thus the formal Frobenius bracket yields **the same
integral golden operator** as a marked piece of the
degree-two Moore graph, after an index-two correction.
No comparison of Q₂ and Q₃ vector spaces is asserted.

The Petersen handoff can be checked directly on the two
matched pentagons. If A is ordinary C5 adjacency on one
rail, adjacency on the other rail reads `A²−2I`
(the distance-two pentagram). On the augmentation lattice
of each rail it is −I−A. Write
`τ=ζ₅+ζ₅⁻¹`, and identify the C5 augmentation with
`Z[ζ₅]` by multiplication by x−1 in the five-cycle
group ring; A acts there as τ. The two-rail adjacency
on the augmentations is then
```
[[τ,1],[1,−1−τ]].
```
Its eigenvectors `(1,1−τ)` and `(1,−2−τ)`
have eigenvalues 1 and −2 and determinant −3. This
is a real integral gluing distinction: the mode
decomposition is an isomorphism after inverting 3, but
modulo 3 the operator minus I is nonzero square-zero,
of rank one over Z[ζ₅]/3=F81. The constant rails
separately give 3 and 1. This is a different 3-primary
obstruction from the geometric deck swap and from the
5-primary Galois failure below.

There is an independent 5-gluing at the constants seam.
Evaluation at 1 and ζ₅ sends Z[x]/(x⁵−1) into
Z × Z[ζ₅] with image precisely the pairs that agree
modulo (1−ζ₅), with residue field F₅: changing a
polynomial representative by Φ₅ changes its value at 1
by 5. Modulo this seam τ=2. Consequently the augmented
1 eigenvector reduces to (1,−1), joining the constant
1 line, whereas the augmented −2 eigenvector reduces
to (1,1), joining the constant 3 line. This second gluing
joins **unlike** integral eigenvalues separated by 5;
it is not the determinant-3 change between augmented modes.
The constants themselves carry the separate factor 2 in
the change to the symmetric/antisymmetric eigenvectors.

## 5. The missing 5-adic digit is not a formal choice

The formal companion matrices reduce on the common
line `ℓ=span(1,−1)` modulo 5, with eigenvalue p.
For p≠5 this follows from rational 5-torsion
`(0,0)` and `a_p≡1+p mod 5`; it holds at p=5 by
the point count. The integral algebra generated by A₂
and A₃ is exactly the index-5 preimage of this line's
Borel in M₂(Z). Indeed Cayley–Hamilton on A, B and
A+B makes the span of I,A,B,AB into the generated
algebra, and its determinant in the four matrix entries
has absolute value 5. In this sense every formal prime
return already lies in that order. For the 3/5 pair
the index is 20; modulo 2 both reduce to the same
order-three operator `[[0,1],[1,1]]`, generating F4.
Its lift `[[0,−1],[1,−1]]` preserves the triangular
norm `x²−xy+y²`, hence also the dual hexagonal lattice.
The index-20 order is exactly the intersection of this
mod-two Cartan-algebra condition and the mod-five
line condition (indices 4 and 5).

There is a literal five-letter action here, not just a
modulus. Write v=(−1,1), w=e₁. In the mod-5 projective
chart the points other than ℓ are [xv+w] for x∈F₅;
the formal companion acts by x↦p x+1 for p≠5.
The Hodge line and its image are exactly 0 and 1.
The 2 and 3 companions generate AGL₁(F₅): their two
products are x↦x+3 and x↦x+4, and the multiplier 2
generates F₅×. On unordered pairs, disjointness recovers
the same Petersen duads as the five inscribed cube labels.
The multipliers 2 and 3 interchange the step-one and
step-two rails and, being odd permutations, exchange the
two face atlases. Translations rotate the rails and preserve
each atlas. This action has order 20, not 60, so it does not
supply the full icosahedral group and does not canonically
name the five geometric cubes. For example the images
of the marked duad {0,1} are {1,3} and {1,4}; their
unique common Moore neighbor is {0,2}.

In basis `((1,−1),(0,1))`, a lift of ℓ modulo 25
is written `span(1,5t)`. It is preserved by A_p exactly
when
```
#E(F_p)/5 + (a_p−2p)t = 0 mod 5.
```
At 2 and 3 the required t are 1 and 3 respectively,
and at 5 the value is 4. These are not arbitrary:
[Fisher's cyclic 25-kernel character](https://www.dpmms.cam.ac.uk/~taf1000/papers/galoiseq.pdf#page=2)
on the real cyclotomic quotient of conductor 11 is
`ψ(p)=1+5k_p mod 25`, with `±p=2^(k_p)` in
F11×/{±1}. Indeed the automorphism indexed by 3 acts
by 16 and 3 represents the cube of 2 in the quotient.
For good p≠5, the actual Tate trace is
`a_p≡ψ(p)+p/ψ(p) mod 25`; hence the formal
condition is `(p−1)(k_p−t)=0 mod 5).
This explains which local mark each matrix sees and why
the common formal lift fails. It parallels the
[separate 3/5 Kummer frames with incompatible origins](absolute_shtuka_kummer_torsor_overlap_20261209.md);
no identification of the two Galois problems is used.

More decisively, the **genuine** 5-adic Tate module has
a common primitive line modulo 25 from the rational
cyclic 25-isogeny described by Fisher. Therefore any
two genuine Frobenius representatives at 2 and 3 are
simultaneously triangular mod 25 in some integral basis;
their additive commutator has determinant divisible by
25. The formal Hodge-frame pair has determinant −5.
There is no simultaneous Q₅ conjugation from that
pair to the genuine 5-adic pair, even before imposing
commutation. This is stronger than the original
formal noncommutation test. In fact the marked-line test
can see more than that scalar determinant: p=2 and 7
have the same a_p=−2 and determinant of the additive
commutator −25, but demand incompatible digits 1 and 2.

The actual completed algebra can also be pinned down.
Frobenius at 2 has distinct eigenvalues modulo 5, so its
integral 5-adic eigenbasis gives both diagonal projectors
in the algebra generated by G_Q; one axis is the common
mod-25 line. At 11 the reduction is multiplicative with
minimal discriminant valuation 1. Tate uniformization
(over an unramified extension if needed) gives a primitive
inertia transvection modulo 5, since the Tate parameter
has valuation 1. In the chosen basis its upper-right entry
is a unit, giving E₁₂ by applying the projectors on both
sides. For the other entry count #E(F₃₁)=25, so the
Frobenius discriminant is 7²−4·31=−75. This is not a
square modulo 125: a possible root would have to be 5u,
with u²≡−3 mod 5. Hence no primitive line can be stable
for Frobenius at 31 modulo 125, and its lower-left entry
has valuation exactly 2. The projectors give 25E₂₁.
Thus the genuine completed order is exactly the level-25
Eichler order, while the formal 2/3 chart gives level 5.

**Absolute-shtuka test, not a construction.** Retain each
crystalline Hodge line and its ordered Frobenius image
in the local fiber, and separately retain the actual
length-two 5-isogeny lattice segment and its cyclotomic
character under comparison. A proposed common integral
chart that erases the second digit or uses only Euler
polynomials fails this explicit control. Compare the
[existing level-11 integral boundary tests](absolute_shtuka_tournament_elliptic_marks_20261209/README.md)
and [Scholze's Gestalten lectures](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85).
The geometric examples motivate preserving both marks;
they do not provide the missing absolute comparison map.

## Independent continuations

* **Geometry:** test the signed cover pencil at degree seven
  in the Hoffman–Singleton atlas, without assuming the
  1+2+2 face partition survives. Start by asking what
  replaces the two distinct pentagonal face systems, not
  by matching a new graph on vertex count alone.
* **Local-to-global arithmetic:** on all three conductor-11
  models, compute both the polarized 5-adic lattice segments
  and the order generated by the local return data. A valid
  comparison must keep the two endpoint models distinct even
  where their rational spectral data agree.
* **Dynamics and other specialties:** use the marked
  signed-return order to test which additional Collatz
  shortcut cycles give nontrivial Moore-compatible rail
  data. Keep the graph-forgetting step explicit. In parallel,
  test which 2- and 5-adic edits in the Lonely Runner phase
  problem and Carmichael's Fermat bank carry actual common
  marks rather than only matching sizes or trace readouts.
