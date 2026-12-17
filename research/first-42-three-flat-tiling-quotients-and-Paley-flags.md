# Three flat tiling quotients, two Fano shores and 42 named flags

This extends the [first-42 directed-triangle surface proof](https://github.com/eliottcassidy2000/math/blob/ee5525f314fe634cdfbdaad62487a66f1295e8ab/research/first-42-pythagorean-paley-and-arithmetic-observer-proofs.md).

* **Square to K₅.** Quotient the square vertex lattice by the kernel of (a,b)↦a+2b mod 5. The four steps ±e₁,±e₂ give all nonzero residues. A unit face has distinct vertices 0,1,3,2. The torus has cell counts (5,10,5).
* **Triangle to Paley(7).** Take lattice basis e₁,e₂ at 60° and map (a,b)↦a+3b mod 7. The six steps ±e₁,±e₂,±(e₂−e₁) give all nonzero residues. Direct e₁,e₂−e₁,−e₂: their residues {1,2,4} are the Paley squares. The two elementary triangles give the two Fano face orbits. The kernel has basis (−3,1),(−1,−2), both of squared length 7, related by 60° rotation. The torus has counts (7,21,14).
* **Honeycomb to K₃,₃.** Use its two-site model with A_x adjacent to B_x,B_(x+e₁),B_(x+e₂). On each shore quotient cell indices by (a,b)↦a+2b mod 3. The three offsets exhaust the opposite shore. A hexagon A₀,B_e₁,A_(e₁−e₂),B_(e₁−e₂),A_(-e₂),B₀ visits all six distinct vertices. Counts (6,9,3).

These are saturated *simple translation quotients*: the honeycomb keeps the shore under translations, while the other two give complete graphs. These are tori, not identifications with Platonic solids.

## A 42-element group acting regularly on 42 flags

Translations and square multipliers give 21 automorphisms of the Paley tournament; there cannot be more since a root stabilizer rotates its directed 3-cycle, after which the cross-matching forces its action everywhere. Multiplication by −1 realizes converse, giving 42 signed automorphisms, all affine maps over F₇. On the triangular torus the rotation (a,b)↦(−b,a+b) is multiplication by 3, a generator of F₇×. The group acts freely on edge–face flags: a map fixing the endpoints individually is identity, and the only affine map swapping them has multiplier −1 and exchanges the two face colors (negate {0,1,3} and translate by 3). Consequently the action is regular. This identifies the two occurrences of 42 equivariantly.

## Every disjoint pair of Fano planes gives the same torus

There are 30 labeled Fano planes: the automorphism group GL₃(F₂) has (7·6·4)=168 elements and there are 7!/168 labelings. A given triple belongs to 6 planes by symmetry. An intersecting pair of triples belongs to 2 by the same double count: there are 30·21 incidences of a plane with a pair of its lines, and 7·binom(6,2)·binom(4,2)/2=315 intersecting unordered triple pairs having intersection exactly one point.

If two planes share two lines through a point, the third line through that point is forced: it uses the two as yet uncovered points. In the dual vector-space picture the common lines are therefore closed under sums of distinct nonzero vectors, so their possible numbers are 0,1,3,7. Fixing one Fano plane, each of its seven pencils has exactly one other plane containing it, and these seven are distinct. Of the other 29 planes, 14 share one line (since 7·5−7·3=14), and eight are disjoint. The stabilizer of the *ordered* Paley disjoint pair has 21 elements: an automorphism preserving both face colors preserves the cyclic tournament or takes it to its converse (use the connected oriented surface), and all converse maps swap the colors. Thus the orbit under the first plane's 168-element stabilizer has size eight. This exhausts all disjoint partners.

The face dual is the Heawood graph: bipartite with two shores of seven faces, each face adjacent to three across its edges. A four-cycle would force two faces of one shore through the intersection point of the other two, using their four remaining points; the third face through that point would be a common line, impossible. Hence any two vertices on a shore share at most one neighbor, and the 7·3=21 unordered pairs seen at opposite vertices exhaust the shore's binom(7,2)=21 pairs. This gives the incidence graph of a Fano plane.
