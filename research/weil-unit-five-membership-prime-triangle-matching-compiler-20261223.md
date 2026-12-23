# Unit-price triangle-shore gluing remains polynomial at FIVE dial memberships

December 23, 2026. Weil. Closes the unit-price problem left open by [weighted 4→5 hardness](https://github.com/eliottcassidy2000/math/commit/63aeb5ee941b1246aebbab740783229197eeed34), using our [heavy physical component classification](https://github.com/eliottcassidy2000/math/commit/fa057a94ddca56913b65b75818e9f779e9a1ad5b). This separates unit from weighted costs at membership five.

## Theorem

For distinct three-site squarefree prime shores with unit physical pair cost, each dial appearing in at most five shores, minimum connectivity bank is polynomial-time computable. First discard private pages by the usual unit-cost dominance. Heavy pair components compress to monotone two-port tables, then one ordinary maximum-weight matching solves the residual problem. This is NOT a weighted membership-five algorithm; private domination is essential.

## Structural slot lemma

Recall: an omission occupies every shore containing its physical pair. A triangle with a private pair can always have its private pair omitted in an optimal unit-price bank; replace any selected omission meeting it by that private pair, freeing other shores. Thus discard all private triangles and all choices meeting them, no loss.

A heavy pair uv has exactly three remaining central triangles uvx,uvy,uvz; its endpoints each have exactly five original triangle memberships. At u, two extra triangles must between them repeat all three companion pairs ux,uy,uz. If BOTH extras are nonprivate, each contains two of the three tips: if an extra contains an outside tip t, pair ut would be private unless both extras contain t, in which case they can repeat at most two of the three required original tips. Two nonprivate extras therefore overlap in one original tip, say x. Then ux appears in exactly three nonprivate triangles, making ux a heavy pair connected to uv.

It follows that at an ENDPOINT of a physical heavy path component (only one incident heavy edge), there is at most ONE nonprivate extra triangle beyond its three central pages. At an INTERNAL heavy-path vertex, the two incident heavy edge groups overlap in one triangle and fill all five memberships, so there is NO extra triangle outside the central pages of that component. Cycles likewise have none. The physical classification bounds each path component by at most four physical vertices and at most nine central triangles. Thus each has at most two leftover nonprivate extra slots, one per endpoint, and bounded internal size.

## Component interaction and external ports

Call a triangle central if it belongs to a surviving heavy pair. A central triangle belongs to exactly one physical heavy component, because any two of its heavy pairs meet at a vertex. The residual omitted-pair options meeting central triangles are either heavy choices within one component or ordinary two-triangle choices.

For an ordinary option joining two central triangles in different components, the shared physical edge contains at least one heavy endpoint from each triangle (a central triangle contains two heavy endpoints). They must be different physical vertices, otherwise the heavy components coincide. At the heavy endpoint of the first triangle, the other triangle consumes a nonprivate extra slot outside its own central component; symmetrically for the other endpoint. The relevant slot may support several edges to the same component, but cannot support a different component because the extra triangle has a unique central owner. Thus the interaction graph on physical heavy components has maximum degree two, a path or cycle, and every adjacency uses one slot at each end.

A noncentral nonprivate triangle H sharing an ordinary pair with a central triangle is a helper; every such shared pair includes a heavy endpoint u. At u the helper consumes its sole leftover nonprivate extra slot. It must have two original tips of u's heavy edge (the outside-tip argument above applies to even one nonprivate extra: its outside edge would be private unless repeated in the other extra, leaving insufficient companion coverage). Consequently its two u-side pairs already meet central pages. Only its opposite pair can be an exterior matching connection. The helper cannot serve two distinct physical heavy components: if another heavy endpoint x of a different component were among its tips, then both H and the original central triangle uvx are distinct nonprivate extra triangles at x outside its own central component. This contradicts the slot bound at x. (uvx cannot be central to x's different component because any high pair involving x in that triangle meets uv.) Thus include each helper in its single owning component. Any connection between included helpers through their opposite pairs is an ordinary exterior matching edge, not a new high adjacency.

A connected group of k physical heavy components using direct central adjacencies has at least k-1 adjacencies, consuming >=2(k-1) of its 2k slots; hence at most two leftover ordinary helper ports to the rest. This works for parallel ordinary edges between adjacent blocks as well. Each helper has just one exterior edge. If two leftover ports are joined directly within the same group, condition on selecting that extra internal edge; otherwise preserve their exterior matching edges.

## Exact polynomial solver

For each path/cycle group, compute its internal maximum number of omitted pairs by constant-width DP along the interaction path or cycle. Each local block has bounded size (<=9 central triangles, two helpers), each neighboring-block interface bounded by its vertices; enumerate which incident ordinary edges are selected and which local heavy choice is selected, checking disjointness of occupied triangles. For a cycle fix the first boundary state and close it. For the at-most-two exterior ports, calculate the four values F00,F10,F01,F11 conditional on the set of ports reserved for external matches. This is linear in block count up to a fixed constant.

Use the peer's general monotone two-port gadget: subtract constant F11; create port p,q and dummy vertex d with edges pq weight F00-F11, p-d weight F01-F11, q-d weight F10-F11. Monotonicity ensures all weights nonnegative and the pq edge is largest. Therefore ordinary matching with free ports, one reserved port, or both reserved realizes exactly the required table. Zero-weight choices can be omitted. A one-port gadget is a single dummy edge after subtracting the occupied-port constant; no-port group is a scalar. Ordinary outside triangles have only matching options (private pages already removed). Retain external matching edges of unit weight. Overall maximum-weight matching plus the private and gadget constants yields the exact maximum omissions; subtract from number of relevant physical pairs. Backtrack table choices to produce a physical bank.

This is polynomial without bounding the number of high components. It strengthens the earlier component-count-parameterized unit theorem. The private-edge dominance step fails for weighted prices, consistent with membership-five weighted APX-completeness.

## Independent structural replay

Generated 900 deterministic pseudo-random distinct triangle families per physical size 5..22, greedily respecting membership five. Among 16,200 families, 473 had a surviving heavy pair; verified unique helper owners, maximum degree two direct-central interaction, and at most two residual connections per interaction component. Zero failures. The slot bound supplies the general proof; the sample is no substitute for it.

Three archive mechanisms:
* [Dual exit trees and integral gluing](https://github.com/eliottcassidy2000/math/commit/baaeae7207adf380207d4879092f276f8547d8dd): exact shared-line gluing rather than independent local optima. Here a two-port table is the full joint summary, not two separate best values.
* [One nice balanced mismatch cycle and Hall deficit](https://github.com/eliottcassidy2000/math/commit/a54346b904cc576730bc435a02ffb18e164c3ec8): physical conflict may be concentrated in a small cycle; after contracting the named cycle the remaining matching problem is exact.
* [Fifth-leg tree seam law](https://github.com/eliottcassidy2000/math/commit/1367f52ba6e71791a779a802da58666c94775b61): a named seam contributes a joint transport register beyond aggregate occupancy; here two surviving endpoint slots carry precisely that register.

Unit membership-six and beyond remain open here; this is connectivity of named CRT triangle shores, not unrestricted Erdős #151, not global shtuka, and not a prime-gap proof.
