# The square–hexagon move group contains actual periods, not just rational directions

Consider any finite polygonal dissection of an equal-area square and regular hexagon, with translation vectors v_i, and align the target by −v_1. Put G=sum_i Z(v_i−v_1). The [four-move paper](https://github.com/kanicoro0/regular-polygon-four-translations/blob/main/paper/main.tex) gives the rational-span constraint. Working in the literal quotient C/G strengthens it integrally:

* G contains the hexagon's entire natural center-to-center translation lattice Λ_h.
* G contains one full side vector of the square (one of its two unoriented choices).
* If there are four moves, exactly one of those two side directions has its full side in G, and Λ_h+Z e is a finite-index subgroup of G.
* In the published example, that index is exactly 2.

## Cosets instead of quadratic moments

For a side direction, make an element of the free abelian group on C/G by summing oriented starting endpoints minus ending endpoints, taking both opposite sets of parallel sides. The test is additive under a polygonal cut and invariant under moving a piece by G: subdividing a side telescopes, and every new internal cut cancels with opposite orientation. Thus the two polygon boundaries give equal counts in each direction. Square and hexagon share at most one direction (hexagon sides have angles modulo 180 degrees differing by 60 degrees). Every unshared directional count is zero on its own surface. The possibly shared count is also zero on each polygon separately, since the sum over all directions is zero by telescoping along the whole boundary.

For adjacent radii u,v of a centrally symmetric polygon, the zero directional count gives the multiset equality {[u],−[u]}={[v],−[v]}, after removing the common center by a translation. In particular v is congruent to u or −u. For the square this says that v−u or v+u belongs to G, and both are full square side vectors.

For the regular hexagon, write three consecutive radii as u,v,w=v−u. Each belongs to ±[u]. If [v]=[u], then [w]=0, so all radius classes are zero. Otherwise [v]=−[u] and [w]=−2[u]; again either [u]=0, or 3[u]=0 and [w]=[u]. The consecutive radii therefore alternate in the quotient (with the zero case included). This shows u+v and v+w belong to G. They are precisely the two neighboring center translations across the corresponding sides, and generate Λ_h. The argument works on the actual subgroup, without factoring out its rational span or testing moments.

With four moves rank G≤3. The rational spans of the square and hexagon period lattices have zero intersection: multiplying a rational intersection vector by a common denominator would give a literal shared nonzero period, which the [equal-area norm obstruction](hadamard-mondrian-period-obstruction-and-petersen-holonomy.md) forbids. Both square sides would therefore give rank≥4. The subgroup Λ_h+Ze has full rank three.

## Exact index of the published example

In the paper's notation take u=v_B−v_A, t=v_B−v_C, e=v_D−v_A. Its hexagon center lattice has basis (3/2,√3/2), (0,√3), which in the independent G-basis (e,u,t) are e+t and e−2u+2t, using the paper's coordinate identities. Together with e their determinant is 2. Thus the index-two class is a genuine extra move direction modulo the forced subgroup, not a shortage of real dimensions. The note does not claim this index is forced for every four-move dissection. Whether index one can occur is a distinct, integral question.

This is consistent with square and hexagon having no common marked period: the assertion is that the move group contains the different hexagonal periods and one square period, not that the two period lattices intersect.

## The same integral ledger proves rigid prism moves

For equal-height right prisms with these bases and parallel axes, suppose there are exactly four 3D move vectors; let G now denote their difference group in R³ and π horizontal projection. Two choices of weights on the same face-edge flag give a direct proof of [the prism rigidity conclusion](https://github.com/eliottcassidy2000/math/blob/ed95fcca3d6b22e73dea5c799baa47d80c7883bd/research/erdos-mondrian-four-prism-moves-must-be-horizontal.md), and additionally retain the exact integral containment.

For each unoriented horizontal direction d, keep the vertical facets parallel to d, orient their boundaries by the outward normal, and keep their vertical edges with the inherited sign. This is additive on polyhedral pieces: subdivision of a vertical edge telescopes for endpoint weights and adds lengths for length weights, and opposite internal facets give cancelling oriented boundaries. Horizontal and oblique facets are ignored. Moving a piece by the appropriate group element does not change either of the following weighted flags.

1. Give each retained edge its signed vertical length times the delta mass of its horizontal point in R²/πG. On a right prism the flag is, up to a global sign, height times the planar endpoint count. The planar coset proof therefore forces Λ_h and a full square side into πG. In particular πG has rank three; since four moves give rank G≤3, horizontal projection is injective on G and on its rational span.
2. Instead give each oriented vertical edge the delta mass of its start minus that of its finish in R³/G. On a right prism this multiplies the planar bottom-edge endpoint current (now located in R³/G) by (1−T_h), up to a common sign, where T_h translates vertically by the shared height. The class of the height vector h has infinite order: otherwise a nonzero vertical vector would lie in G, contradicting the first step. On finitely supported group-ring elements (1−T_h) is then injective, since a nonzero finite support cannot be invariant under an infinite-order translation. Cancel it.

The directional coset argument for the two bases now runs in the full R³/G (the two base heights need not be identical), so the *horizontal* Λ_h and one horizontal square side belong to G itself. These three rationally independent horizontal vectors exhaust rank G, and every displacement difference is horizontal. The common vertical shift is exactly the base-height difference, since the union of the translated pieces must have the target's vertical extent. The proof does not assume that cuts are horizontal or vertical.
