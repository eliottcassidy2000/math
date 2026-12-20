# The five-point doubling clock: elliptic torsion, Petersen, and the Riesel wheel

This is a small exact model following the archive's [Petersen–Picard bridge](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/nim39_fraction_dynamics_20261210/PETERSEN-PICARD-CURVE.md) and [signed torus pairing](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/staircase_torus_pairings_moore_signed_winding.md). It distinguishes a relation, its topology, its finite return permutation, and an integral winding lift.

## One five-point group gives both Moore degrees

Over F₅, E: y²=x³+3x+2 is nonsingular, with points O,(1,±1),(2,±1). Hence E(F₅) is cyclic of order five. Fix a generator and identify it with Z/5. The nearest-neighbor graph on the point set is C₅, degree two and diameter two.

On its ten unordered pairs, join disjoint pairs. A pair has exactly three disjoint pairs (choose two out of the three remaining labels); disjoint pairs have zero common neighbors and intersecting pairs have exactly one. This is the Petersen graph, the cubic diameter-two Moore graph. Moreover A_i={i,i+1} and B_i={i,i+2} exhaust the vertices. The A pentagon runs by ±2, the B pentagon by ±1, and the matching joins A_i to B_(i+2). Doubling sends A_i to B_(2i) and B_i to A_(2i+4), so it interchanges the pentagons and its square reverses the cyclic directions. On the elliptic curve this acts on E(F₅) by doubling; it is not a claim that multiplication by two is an automorphism of the entire algebraic curve.

The same integer 2 has multiplicative order four modulo 5. This is the actual mod-5 clock of the [Riesel cover](https://cs.uwaterloo.ca/journals/JIS/VOL28/Finch/finchs1.pdf#page=5), not just an occurrence of the numeral four. The arithmetic cover still needs its other five rows.

## Tournament orientation and the actual affine factor

A translation-invariant tournament on the five points chooses one representative from each opposite pair {±1},{±2}. Doubling cycles the four choices {1,2}→{2,4}→{3,4}→{1,3}→{1,2}; the second iterate is converse. Each tournament has full automorphism group C₅: once a vertex is fixed, the arcs inside its out- and in-neighbor pairs force all four other vertices fixed. The normalizer of these translations in S₅ is AGL₁(F₅): conjugation sends the translation by 1 to the translation by some nonzero a, forcing i↦ai+b. Its quotient by translations acts regularly on the four orientations.

AGL₁(F₅) is the very affine factor contributed by the order-ten dihedral group in [Lemma 2 of the divergence manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf). The single marked factor is not divergent: its own next group of automorphisms is again AGL₁(F₅). Indeed an automorphism must preserve its unique subgroup of order five, and the conjugation relation with a generator of the order-four scalar group forces the automorphism on the scalar quotient to be the identity. The remaining choices are exactly the twenty inner automorphisms. The paper's divergence uses the interaction of four slots with the expanding center, not the orbit of this one clock.

For any odd prime p let d=ord_p(2). For a power 2^k put L=d/gcd(d,k). If L is even, every orbit of 2^k on nonzero differences contains an opposite pair, so no translation-invariant tournament is fixed. If L is odd, the orbits occur in opposite pairs and there are exactly 2^((p−1)/(2L)) fixed tournaments. In particular the shortest orientation period under doubling is the full 2-primary factor of d. Counting exact orbits by divisor subtraction gives this table for the six Riesel primes:

| p | d | Period : number of orbits |
| ---: | ---: | --- |
| 3 | 2 | 2 : 1 |
| 5 | 4 | 4 : 1 |
| 7 | 3 | 1 : 2; 3 : 2 |
| 13 | 12 | 4 : 1; 12 : 5 |
| 17 | 8 | 8 : 32 |
| 241 | 24 | 8 : 2^37; 24 : (2^120 − 2^40)/24 |

Thus the 241 divisor has a genuine 24-phase arithmetic clock, but some tournament orientations need just eight phases. They are different observers of the same multiplication action.

## What the topology and knot forget

Use the Alexandrov topology of directed reachability. A finite translation-invariant preorder on a cyclic group is necessarily a coset equivalence: the forward differences contain zero and are closed under addition, so finiteness supplies additive inverses. On C₅ the only translation-invariant choices are therefore discrete and indiscrete. All four full cyclic tournaments collapse to the indiscrete topology. If the basepoint is marked and edges are added along the pentagon one at a time, intermediate topologies do appear; the four-edge directed path has chain topology before the fifth arc closes it. The mark, not a continuous deformation of “amount of topology,” makes that refinement possible.

On the standard marked torus R²/Z², the oriented embedded line t↦(a t,5t) for gcd(a,5)=1 has first return i↦i+a on the five section points {(i/5,0)}. Thus slopes (1,5) and (2,5) realize the two pentagon clocks on a section; any full turn of (2,5) winds twice in the first coordinate. Slopes (2,5) and (7,5) give the same finite shift, but different integral homology classes in the marked torus. This is the small winding ambiguity behind the archived signed-pairing comparison. It neither identifies the Petersen graph with a knot nor identifies an unmarked tournament with a torus.

## Where the planar vs. Platonic boundary actually enters

For face size r and valence s in a regular cellulation, the sign of vertex angular defect is the sign of 1/r+1/s−1/2. With r,s≥3, equality gives exactly the three flat symbols (3,6),(4,4),(6,3); positivity gives the five spherical symbols (3,3),(3,4),(4,3),(3,5),(5,3). This is the precise 3-to-5 classification, distinct from the Moore degree change. The common reason five is the last valence at triangular spherical vertices is 1/3+1/6=1/2. An unbranched torus cover cannot produce a sphere (Euler characteristic multiplies by the degree), so the older branched triangular-torus construction retains indispensable information.

The [hexagon's three-rhombus seam](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/hexagon) and [Mondrian's four-way seam](https://github.com/FreemanSlaughter/perfect-mondrian/tree/main/four-way-junction) show why link data must be retained. At the first center the three rhombi contribute 120° sectors; at the four-way point the four rectangles contribute 90° sectors. Both sum to 360°. The four-way positive-length seam link is C₄, while counting every pair touching at the point gives K₄; two diagonal pairs touch only at the point. In the [24-square seed](https://github.com/platers/mondrian-problem), the marked cut 5/24 is transported by the 24/25 stretch to 1/5, exactly the outside frame's cut. Equal area alone cannot enforce this alignment. This is a concrete case where remembering the marked seam and transport, rather than merely the topology or shape count, produces the new configuration.
