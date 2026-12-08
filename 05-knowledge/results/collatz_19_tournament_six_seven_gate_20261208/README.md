# Six even steps, six odd steps, and a one-arc six–seven gate

The plane question here means the one left by [OpenAI's five-color obstruction and its formalization](https://github.com/openai/math/tree/main/preprints/The-Euclidean-plane-is-not-five-colorable-September-23-2026): six or seven colors for all unit contacts, without a measurability assumption. No direction of that remaining dichotomy is proved. The result is an encoding into **ordinary acyclic colorings of a tournament**, in addition to the previous marked symmetry encodings.

## 1. A finite voltage geometry instead of embedding the whole tree

Use the shortcut Collatz branches E(x)=x/2 and O(x)=(3x+1)/2. In an odd modulus these are affine maps; to realize their words on integers the source still needs its actual parity history. For example the six-even and six-odd words have source cylinders x=0 and x=−1 mod64. CRT allows either cylinder at every fixed residue mod19, but not both on the same integer. Interpret “six odd steps” in the shortcut clock; six consecutive odd steps are impossible in the unaccelerated integer clock.

Modulo 19,
    E⁶(x)=11x,    O(x)+1=11(x+1),    O⁶(x)=x.
The six-even word rotates through the order-three Eisenstein unit about zero; the single odd branch rotates about −1 and its sixth power closes. This uses the [exact radius-two hex quotient](../snaky_hex_even_collatz_ramanujan_20261207/HEX-QUOTIENTS.md) with ω↦3/2=11. In the unaccelerated formal branches the six-fold 3x+1 map is 7x+3 mod19 instead; its sixfold itinerary is not a legal ordinary Collatz parity word.

The two rotations already produce translations:
    O ∘ (E⁶)⁻¹ : x ↦ x+10  (mod19).
Upstairs, on Z[ω], take the two affine rotations z↦ωz and z↦ω(z+1)−1. Their translation difference is ω−1; conjugating it by the first rotation generates exactly the translation ideal (ω−1), of index three. The full group is those translations semidirect the order-three rotation. That distinction vanishes in the 19-address quotient because ω−1 is a unit there. This proposes a **voltage graph**: keep the affine transport on a small lattice fibre and the ordered parity word separately, rather than forcing every original integer edge to be a short Euclidean edge. It complements the [hyperbolic separated binary tree](../collatz_order_geometry_20261116/LATTICE.md), the [capacity obstruction](../collatz_hexagonal_growth_20261102/GEOMETRY.md), and the [Collatz–Snaky ordered codes](../collatz_honeycomb_snaky_reciprocity_20261208/README.md).

Two exact ways to see where the quotient hides work:

1. **Profinite return.** Modulo 361, O⁶(x)=x+95(x+1). Above every residue other than −1 there is a 19-cycle on its lifts; above −1 the lifts are fixed at this precision. In general put λ=3/2; λ³−1=19/8 gives v₁₉(λ^(6t)−1)=1+v₁₉(t). Thus the orbit length of O⁶ at x modulo 19^r is 19^max(0,r−1−v₁₉(x+1)). A modularly invisible circle is a real advance of the next digit.
2. **A genuinely special palette layer.** For an odd modulus m>1, E⁶ and O⁶ are both the identity iff m divides gcd(2⁶−1,3⁶−2⁶)=gcd(63,665)=7. Thus seven is the *unique common full-return modulus*. On 665=5·7·19, O⁶ is the identity; E⁶ has factors of orders **2,1,3**, respectively, and so order six. On the joint 7×19 register both six-step branches preserve the mod-7 coordinate while distinguishing the mod-19 address. This makes seven a protected CRT color register, not a lower bound on the number of colors.
3. **Order after matching coarse statistics.** For exactly a even and b odd branches, the slope 3^b/2^(a+b) is fixed but the intercept is not. Track intercepts from 0 by appending E or O. For a=b=1,…,6, the numbers of distinct intercepts mod19 are 2,6,16,19,19,19. Four per type is the first full balanced palette of translations; six of each produces all 19 among 924 parity words. These are selectable finite lifts of an odd residue, not alternative forward words at a fixed integer. Proof and exact replay use the elementary recurrence D_(a+1,b)(E(c))+=D_(a,b)(c) and D_(a,b+1)(O(c))+=D_(a,b)(c).

## 2. The 19-site geometry: a literal finite six/seven switch

On the radius-two Eisenstein quotient the six unit displacements are U={1,7,8,11,12,18}. Multiplication by 11 permutes their three opposite pairs. There are three distinct relevant structures:
- Cay(F₁₉,U), a 19-site triangular torus, has independence number 4 and chromatic number 5;
- Paley 19, which orients using quadratic-residue differences on the same sites, has largest transitive subtournament 5 and needs four transitive color classes;
- the [old norm-one field graph](../merge_18_19_11_22_collatz_hn_20261018.md) is on **361 sites**, not this torus. Its residue-coloring cap and the other seven-color constructions cannot be identified by their shared prime label.

Now extend the torus's adjacency by the doubled unit displacements 2U (the Eisenstein distance-two lengths 2). Call the resulting 12-regular graph G. Delete the single edge {0,1} permanently; mark {0,14} (a 2U displacement). With the mark present, the graph has chromatic number **7**: it has no independent four-set, and a seven-color partition is
    (0,4,10), (1,5,11), (2,6,12), (3,7,16), (8,14,18), (9,15), (13,17).
With the marked edge deleted, the graph has chromatic number **6**; an explicit partition is
    (0,1,10,14), (2,11,15), (3,7,13), (4,8,17), (5,9,18), (6,12,16).
There are just two independent four-sets in the latter graph, (0,1,10,14) and (0,4,10,14), and no larger sets. Five colors on 19 vertices would require at least four independent four-sets, since three four-sets and two triples hold only 18 sites. The subset enumerator exhausts these small independence claims. The switch is a real six/seven gate, but in an **address graph**, not a Euclidean unit-distance graph.

A strong geometric boundary makes the warning rigorous. Even Cay(F₁₉,U) with only the edge {0,1} removed cannot be realized by distinct plane points with its prescribed unit edges. Every center other than 0 and 1 has six neighbors with an available linked cycle in its neighborhood, or that cycle cut once to a chain. The underlying six-cycle of displacements is (1,12,11,18,7,8) at each center. All six neighbors lie on its circle of radius one, and successive unit chords change angle by ±60 degrees. The sign cannot reverse inside the chain without revisiting a neighbor. Thus they form a regular hexagon and the center is strictly inside the convex hull. All but two sites would be strict interior points, impossible for a finite noncollinear set. Adding the 2U comparisons, or toggling {0,14}, does not remove that obstruction. This distinguishes the bit model from the [actual metric construction of seven colors](../session61_hadwiger_six_seven_20261025/hexagonal/RESULTS.md).

## 3. An ordinary tournament which carries the six–seven decision

For any finite simple graph F on n≥2 labelled sites v₁,…,v_n construct the following tournament T(F), with no knowledge of F's chromatic number. Between every two successive sites in the linear order insert one copy of a fixed guard tournament D₆ of dichromatic number six. (For a tournament, acyclic color classes are exactly transitive subtournaments.) Orient all comparisons between blocks forward, except that for each edge ij of F with i<j reverse the comparison between the two sites, v_j→v_i. There are n+33(n−1) vertices in the explicit construction below.

- In any acyclic six-coloring, each guard uses all six colors. If v_i and v_j have the same color on a reversed comparison, take any vertex of that color in a guard strictly between them. These three form a directed triangle. Hence the coloring of the sites is a proper six-coloring of F.
- Conversely extend any proper six-coloring of F with any acyclic six-coloring in each guard. No same-colored interblock comparison points backwards, so each color is acyclic globally. In fact the number of labelled six-colorings is exactly Col₆(F)·AcycCol₆(D₆)^(n−1), because the guard extensions are independent.
- The extending argument works also with seven colors. Thus if F is seven-colorable, T(F) has **dichromatic number 6 or 7, and equals 7 iff F is not six-colorable**. The readout is ordinary and unmarked, not an instruction to decode a particular terminal coloring.

### A small literal guard

Use the [Paley–Fano seed](../paley_multicoloring_and_carry_20261021/session23b-palettes/PALEY_MULTICOLORING_AND_CARRY.md) P₇. It needs three transitive color classes: each vertex's three outneighbors form a directed triangle, so any transitive subset has at most three vertices; take a transitive triple plus two pairs for the upper bound. A directed triangle needs two. Let C₃[A,B,C] denote the cyclic three-block join. No transitive color class can meet all three blocks. Therefore D₄=C₃[P₇,C₃,C₃] needs four colors since 3+2+2=7 uses must be served two per color at most. It admits four with block palettes 123,14,24. Let D₆=C₃[D₄,D₄,P₇], on 33 vertices. It needs six because 4+4+3=11 uses; palettes 1234,1256,345 achieve it. The guard comes from actual root triangles, not from arbitrary extra constraints on a tournament coloring.

### Two uses of the construction

**Explicit finite bit.** The two 19-address graphs above give **ordinary 613-vertex tournaments differing in exactly one arc**, with dichromatic numbers 6 and 7. Keep all guards, the chosen order, and all comparisons fixed except v₀ versus v₁₄. Thus the finite bit can be a single comparison without changing total order or padding. Its 7-side is not an ambient-plane lower bound.

**Encode the actual plane problem without committing to a answer.** For each finite point configuration P, use its actual Euclidean unit-distance graph F(P) and build T(F(P)). By the seven-color upper bound and finite-color compactness, the plane admits a six-coloring iff **every tournament in this geometric family** admits an acyclic six-coloring. A single member of dichromatic number seven is exactly a lower-bound witness. This reduction does not tell us which member to build. In the new construction the relevant forbidden pieces are now literal directed triangles through guards. In the [earlier rank-eight paired-contact encoding](../unit_distance_rank8_tournament_defects_20261205/README.md) the token was a defect of a *marked* converse symmetry; here the colorability statistic is invariant on the ordinary unmarked tournament. The [closing-arc atlas](../hadwiger_pollock_closing_bits_20261129/README.md) has a different port-preserving reduction, meant for specifying unit contacts and readouts.

Bonus geometry before adding the guards: sort planar points by a generic linear projection r. Write D_ij=||p_i−p_j||². The original n site comparisons themselves are the signs of
    (r_j−r_i) ((D_ij−1)²−ε)
for small positive ε. The latter term changes sign exactly at a unit contact. In the plane D−1 is bilinear in the four features (1,x,y,x²+y²). Its entrywise square has at most ten quadratic features (including the constant), and multiplying by r_j−r_i gives a real skew sign representation of rank at most twenty on the site block. This concerns the signs realized by weights, not the rank of the tournament adjacency matrix or of the padded guard board.

The two reduction boundaries are complementary: CRT can keep a seven-color register constant while a mod-19 clock turns, but that is only a clock; the separator construction carries *every actual unit-distance inequality into tournament structure* and makes six versus seven unmarked, but no fixed finite arithmetic quotient certifies the correct bit for the plane.

Run node check.js for the guarded clock arithmetic and shuffles, the finite address-graph colorings and lower bounds, and the Paley source checks.
