# Signed simple length-eleven Moore frame and the opposite-pair reassociation

Ordered cycle 54/223, directory 000013, pinned source manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent pure graph geometry. Extends the all-walk magnetic tight frame d0a2b1bcf8ab71eb24357c14bfb6d0e4482e8bf1, simple decagon correction 32fbe708274f81c110550e81c2a40dd217566a15 and the mixed 5/6 two-path frame b92352559195553943685674fb126a3cf770cc15. Also uses the peer's named pentagon tight frame d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18.

## Main theorem

For any degree d diameter-two Moore graph, the signed simple length-eleven cycle tensor is a scalar times the cycle projector P. Set N=d²+1, q=d−1, g=dq²/2, and t11=tr(H^11)/(2g) for the ordinary directed nonbacktracking matrix H. Define a_i for i=0,1,2,3 and a_o as below. Then the coefficient is exactly

λ11=t11−(11N/5)(2a0+a1+a2+a3+2a_o),

where t11=d⁸−9d⁷+36d⁶−84d⁵+132d⁴−154d³+131d²−79d+34.
The resulting polynomial is
2λ11=2d⁸−18d⁷+50d⁶−14d⁵−132d⁴+176d³−156d²+172d+24.
It vanishes at d=2,3; at d=7 gives 1045000, at hypothetical d=57 gives 94687598362500. The number of simple eleven-cycles is g λ11/11.

## Complete overlap classification

A cyclically nonbacktracking closed walk of length eleven having a repeated vertex splits into two segments, each containing a cycle by the tree backtracking criterion. Both segments have lengths at least five, so they have lengths 5 and6 and must be simple cycles. Let C be the pentagon and D the hexagon.

Each hexagon is induced by girth5. If any two shared vertices lie within distance ≤2 around D, their short path in D and the short path (≤2) in C are equal: Moore graphs have a unique path of length ≤2 between distinct vertices. Thus the shared vertex set is closed under those short hexagon geodesics. If it is disconnected, it consists of exactly two opposite hexagon vertices: any additional vertex would be within distance ≤2 of both, forcing their connecting three-edge arc. In the opposite-only case the endpoints have distance 2 in C, with their unique middle vertex outside D. A connected overlap is a path of length 0,1,2 or3 (four shared edges would force a triangle from the remaining paths, and five shared vertices on a length-four path are impossible for the same reason). Therefore the named overlap types exhaust the possibilities.

For a fixed pentagon, the counts of hexagons in these types are
a3=5(d−2);
a2=5(d−2)(d−3);
a1=5(d−2)³;
a_o=5 C(d−2,2);
a0=5(d−2)g−2a1−3a2−4a3−2a_o.

Indeed a 3-edge path of C has nonadjacent endpoints with q distinct simple 3-paths (Moore unique-neighbor matching), one being the original path; each different path gives a hexagon. They are internally disjoint: given the first internal vertex, the second is uniquely forced, and conversely. Thus a3 counts each such overlap once. Hexagons through a given 2-path number q(d−2), as proved in b92352559195553943685674fb126a3cf770cc15; through an edge number (d−2)q² by the hexagon tight frame (diagonal P_ee=q²/N), and through a vertex number (d−2)g by summing the two-path count. Subtract higher overlap classes to obtain a2,a1,a0. For an opposite-only pair, choose one of C's five nonadjacent pairs; two of the remaining d−2 simple 3-paths between its endpoints combine into D and avoid C's unique common neighbor. This gives a_o.

Conversely for a fixed hexagon the pentagon overlap counts are
b3=6, b2=6(d−3), b1=6(d−2)², b_o=3(d−3),
b0=6g−2b1−3b2−4b3−2b_o.
A 3-path has one closing 2-path; total incidence along 2-paths, edges, vertices uses q,q²,g. For b_o choose an opposite pair and one of the q−2 other 3-paths. For d≥3 these counts apply whenever hexagons exist. The d=2 case has no hexagon, so no mixed pair.

## Crucial reassociation multiplicity

For a pentagon-hexagon pair sharing a single vertex, all four sign choices are permitted and each produces eleven started directed walks. A shared nonempty directed path requires the cycles' directions agree on it, giving two choices; moving the splice along the common path produces the same cyclic word. Thus the contributions to the rooted oriented walk tensor for these overlap types are respectively
44(cc^T+hh^T),
22(c+εh)(c+εh)^T.

For two isolated opposite vertices, there are TWO splice locations and four sign choices, giving eight cyclic oriented words if one counts decompositions. But each cyclic oriented walk has exactly TWO decompositions: its two repeated vertices permit switching the assignment of the length-two arm and three internally disjoint length-three arms. The new pentagon uses the length-two arm plus a different length-three arm; the new hexagon uses the remaining two. The repeated vertices are just these endpoints. There is no periodicity (length eleven is prime and a nonbacktracking loop of length one is impossible). After dividing the incidence by two, the contribution summed over all opposite-only pairs is therefore 44(cc^T+hh^T) per pair, exactly the same diagonal allocation as single-vertex overlap. Cross terms cancel across the four signs, separately for each splice. It would be incorrect to halve the 44 allocation without accounting for the two distinct splice locations.

For shared-path pairs there is no other decomposition: the common path is traversed twice in the same orientation, and cutting at any of its repeated vertices simply slides the original splice. For single-vertex pairs only one repeated vertex exists. The classifications of the cyclic words are disjoint.

## Exact signed subtraction

Let X_i be the sum over pentagon-hexagon pairs sharing a path of i≥1 edges of ε(ch^T+hc^T), the signed mixed tensor on aligned orientations.

The edge-pinned frames are λ5 P and λ6 P, so multiplying and symmetrizing gives Σ_i i X_i=2λ5λ6 P. The two-edge-path mixed frame in b92352559195553943685674fb126a3cf770cc15, with coefficient μ56=2d[dq²−2], gives Σ_{i≥2}(i−1)X_i=2μ56 P. Subtract:
Σ_i X_i = 2(λ5λ6−μ56)P.

All diagonal sums over nonsimple walks are also scalar frames, since each pentagon or hexagon has the constant overlap counts just calculated. Explicitly the pentagon diagonal coefficient multiplier is 44(a0+a_o)+22(a1+a2+a3); the hexagon counterpart substitutes b for a. The cross part is 22Σ_i X_i. Therefore the entire nonsimple tensor is tight. Subtract from the all-walk tight frame and divide by 22 to obtain the simple eleven-cycle tight frame.

There are gN/5 pentagons and the number of nonsimple directed started walks is (gN/5)·22(2a0+a1+a2+a3+2a_o); since each simple cycle contributes 22 started walks and its signed vector squared norm is eleven, taking the trace yields the stated formula. Use p_j recurrence and adjacency trace recurrence from the magnetic theorem to obtain t11. This derivation is valid for d≥3; for d2 the graph is C5, and the displayed λ11 polynomial evaluates to zero.

## Archive bridges

* October 17 S39 polygon ladder of finite unit-distance graphs (78d53e19921b243c39ff7e6770b5d29d8c12ed41): Kloosterman moment traces count closed walks whereas core theta graphs are refined structures. Here the 2/3/3/3 four-arm core is the precise extra correction needed beyond the simple cycle trace, with no arithmetic equivalence asserted.
* Eleven-wedge sharp stability with disjoint cycle payments (fc2d85f9a81c4bf9a2b22eecc8b2fc562922c1ad): the opposite-offset cycle payment must be divided by the actual reassociation multiplicity, not inferred from size eleven.
* Fixed-phase prime theta board with order-three torsion (28d2853e511ed74d3a59aee4b91c882fbfd3b7cb): the three interchangeable long arms give a finite marked ambiguity; there is no primality conclusion from the geometric model. The peer's all-interval product circuit census 3661f8e48dbf4e537632ae9e2b771c9cc25d57b3 likewise distinguishes a named bracket structure from its unmarked output. The current four-core tournament spectral decoder 6805e0a2b9fa76632ab3d0ff2fd45a01d7ce6e7d loses an ordering bit even when it recovers sizes, an analogous warning.

## Exact direct verification

Enumerated every simple length-eleven cycle of the 50-vertex Hoffman–Singleton graph from its two 5×5 arrays. Start at minimum vertex, DFS without repeats, take one orientation by comparing second and final vertex. Count 11,970,000, and for a directed pentagon flow of norm²5 the squared circulation total is 5,225,000, exactly 5λ11. The initial erroneous single-splice count would have predicted 12,033,000; the explicit opposite-pair reassociation corrects precisely 63,000 cycles. Peer Moore57 65-site overlap cutoff (abstract-structures 6ddea9e3a84d0bfc659aa472992164bc299e10f7) similarly uses the no-4-cycle incidence condition to refine a global count, but its packing criterion is independent of this signed frame. Moore57 existence and simple cycles of length twelve or higher remain open.
