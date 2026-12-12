# Repeated parallel ports: an exact count of the formal calibration components

The [pendant calibration theorem](hadamard_parallel_seam_minimal_pendant_calibration_20261212.md) reduces repeated ports to connected reciprocal-factor equations. For one isolated parallel bundle, the component structure and minimum tag cover of those equations have a closed form.

Build the ordinary bipartite incidence graph B: left and right vertices are the actual ports, and an original seam is an edge (duplicate edges may be collapsed). Omit isolated vertices. Let c be the number of connected components of B, and r the number of those components with a matching of size at least two. Then:
* There is one reciprocal-factor component for every unordered pair of distinct ordinary components.
* There is one additional component inside each of the r components with a two-edge matching, and no internal component for a star.
* The exact minimum number of pendant tags that anchor **all formal components** is max(c-1,r) for a nonempty seam bundle. This is therefore a sufficient physical calibration count. It is not a claim that every unfixed formal gauge yields two physically realizable pencils in the repeated-port setting.

The two extremes are immediate: distinct nonrepeated ports give c=m,r=0 and m-1 tags as before; one connected repeated-port incidence graph with a two-edge matching needs one tag. For a connected star there is no valid two-port product at all, and zero tags suffice.

## The pair graph and its connectedness

The reciprocal-factor graph's vertices on one side are unordered pairs of distinct ports that have distinct neighbors; an edge goes to an opposite-port pair exactly when the two pairs can be matched by seams. Thus it is the graph of two distinct tokens taking simultaneous one-step moves between left and right shores. Omit pair states that have no such step. The identities of the ordinary components containing the two tokens cannot change.

For tokens in different ordinary components all same-shore states are connected within that pair tag: each token can follow its own path, and the two lengths can be made equal by padding the shorter with two-step backtracks. The parity of the two walks already agrees when the initial and final token pairs are on common shores.

For tokens inside the same connected B, choose a left vertex h of degree at least two (such a vertex exists if there is a two-edge matching). The two-step graph on left ports joins vertices with a common right neighbor and is connected. For a feasible left pair, choose the token nearer to h in this graph, and a shortest path from it to h. That path cannot pass through the other token. A step x to z via right port t can keep the other token still by sending it through any alternate neighbor and back. If it has no alternate, the other token is a leaf with sole neighbor t. Feasibility then guarantees x has an alternate neighbor; keep x still and move that leaf to z instead. Now the moving token can follow the remaining shortest path with x stationary, since x has at least two neighbors. These are all legal two-step pair moves. Thus any feasible left pair reaches a pair containing h.

Keeping h still via an alternate right port, the companion can follow paths in the two-step graph with h removed. Every such component contains a neighbor of h in the two-step graph. If companions x,y are such neighbors, choose right connectors t,s to h. If they coincide, move x to y through that port while h uses another. If they differ, take the intermediate port pair {t,s}, matching x to t and h to s on the way out, then t to h and s to y on the way back. Hence all h-pairs are connected, and all right-pair states with incident edges join them. This proves the full component description.

## Count the tags

A tag on any port of an ordinary component anchors all cross components involving it, since that port can be paired with a same-shore port of any other ordinary component. It anchors its own internal component if one exists: any vertex in a graph with matching size two belongs to some such matching, by replacing the incident edge at its neighbor when necessary. Thus every rich ordinary component must receive a tag, and at most one ordinary component can remain untagged. Both restrictions are simultaneously attainable with max(c-1,r) tags. The existing reciprocal edge equations propagate each anchor throughout its whole pair component.

An exhaustive binary incidence check through four ports on each side found no disconnected nonempty internal pair graph for a connected B. The proof above applies to arbitrary sizes; it does not assume degree regularity or an edge count.
