# Erdős #151: tiered seeded blocks and exact list-color receiver universality

2026-12-22. Extend [Euler's arbitrary seeded-block SDR](https://github.com/eliottcassidy2000/math/commit/2819265821dd7caaa9c2b45c56c88885ff20a21c). No degree bound: the fully pinched closure is now independently reported by the team, while the partly pinched case and general conjecture remain open. This note provides a distinct global sufficient condition.

## The tiered theorem

Partition the host G into blocks, give each block a totally ordered integer tier (ties allowed), and keep a triangle-free seed S using only edges internal to blocks. Demands are the original nontrivial maximal cliques not already hit by the seed.

A demand is pure if it meets only blocks of one tier; otherwise it is descending. Impose:
1. Every pure demand meets at least two blocks. Within each tier match these pure demands to distinct blocks that they meet.
2. Reserve in each matched block every vertex of its matched pure demand (only the intersection with this block). Assign every descending demand C a distinct source vertex s_C in a highest-tier block of C, outside the reserved set. Its target list L_C consists of the vertices of C at strictly lower tiers.
3. In each block, the seed graph induced by its assigned descending source vertices admits a proper list coloring by their lists L_C (the colors are actual lower-tier vertices, not blocks).

Then a triangle-free selector hitting all original nontrivial maximal cliques exists. In particular condition 3 is automatic for independent descending source pools. More generally it follows if the induced source graph has degeneracy d and every list has size at least d+1, or if a chosen elimination order has fewer later neighbors than each site's list size.

Proof: apply Euler's marked short-cycle proof separately in each tier to its pure demands and seed. Its proof uses original maximality: in a bad sink anchor any extending vertex produced is in the original graph, and the terminal demand has no vertices at other tiers. At most one emitted edge per block handles its pure demand. Add for every descending demand the edge s_C to its assigned lower target. Every demand is now hit. Orient the added intertier pairs downward (strict tier decrease), and intratier pairs by their emitting blocks. Each vertex is the source of at most one added edge, because descending sources are distinct and disjoint from all possible pure sources of its own block. Duplicate pure pairs may be assigned either emitting end.

Any triangle within a tier was already excluded by Euler; consider one meeting multiple tiers. If precisely one vertex is of maximum tier, both edges from it to lower vertices would be descending pairs emitted by it, impossible. If two vertices have maximum tier and belong to different blocks, their edge is a pure emission, and one of them would emit both that edge and a descending pair, impossible. If the two maximum-tier vertices belong to the same block, their joining edge is in the seed; proper list coloring prevents their descending pairs from ending at the same lower vertex. This excludes every new triangle. The proof does not require the source sets to be independent: it prices collisions exactly in the seed's induced source graph.

With named sources and a fixed pure-demand SDR, condition 3 is also necessary for this prescribed lift: a repeated lower target at adjacent sources forms a triangle with their seed edge. Thus the tiered construction separates an ordinary Hall matching, the pure marked-cycle criterion, and genuine list-coloring, rather than hiding all three inside a single heuristic quotient.

The descending source SDR itself is computed on vertices (not blocks), with the reserved vertices removed. The pure assignments are a separate block matching. There is no claim that a compatible assignment always exists. If some demands remain unmatched, delete a transversal of those original demands after constructing the selector for the matched original maximal cliques. This inherits the Ramsey deficit H(n-|transversal|), as in Euler. No re-maximization after deletion is used.

## Exact universality of the descending receiver bank

Take ANY finite triangle-free graph F on source vertices U, and any finite color set W (at least two colors). Give each u a nonempty list L_u contained in W, with lists of adjacent sources incomparable by inclusion. The following finite host realizes the list-coloring instance, with two blocks U and W and tier U>W:

* Inside U use F as both host graph and seed.
* Make W a complete graph in the host, keeping just one edge of W as seed.
* Join u to exactly its list L_u in W.

For each u, the clique C_u={u} union L_u is maximal: no new color can extend it, and an adjacent source would extend it precisely if its list contained L_u, prohibited by incomparability. Every maximal clique with at least two sources is already hit by F, and any nontrivial maximal clique entirely in W is hit by the seed edge (it must be all of W). Thus the unhit demands are exactly the C_u.

In the prescribed descending architecture the source is uniquely u and its target list is exactly L_u. The triangle-free selectors extending the seed by exactly one such emission per source are in bijection with the proper list colorings of F. Necessity follows because any repeated color at adjacent sources closes a triangle; sufficiency is the tier theorem. This does NOT assert equivalence between unrestricted #151 and list coloring; selectors with other shapes are not being ruled out.

An explicit all-order family: let W={b_0,b_1,...,b_r}, let U={u_1,...,u_r}, and set L_(u_i)={b_0,b_i}. The list condition is automatic. Choosing b_i for every source works, and all permissible lifts are in bijection with independent sets of F, via the subset choosing b_0. The total number is I_F(1). For F=K_(a,b), r=a+b, this count is 2^a+2^b-1. With r>2 the old one-emission-per-block SDR is impossible for this fixed partition, since r unhit demands compete for two blocks. Taking a=b>=3 even makes the number r+ab+1 of original nontrivial maximal cliques exceed the number 2r+1 of vertices, so the original vertex-SDR on ALL maximal cliques fails outright. Nevertheless the seeded multi-emitter construction succeeds.

The same family permits the seed in W to be any fixed nonempty triangle-free subgraph. Its internal structure is irrelevant because each higher source emits only once. This separates the upper-source list-coloring obstruction from the lower-target graph's coloring.

## Three historical crosswalks
* [March source/sink quiver mutation](https://github.com/eliottcassidy2000/math/commit/9c44ac4b3bbbb23aaacfc3ef2a91c942db851e51): directional extremality makes certain transports harmless, without requiring elimination of cycles everywhere. Here strict tier direction isolates the only possible same-tier feedback.
* [Rooted Mersenne cheap-trade acyclic orientations and Fibonacci fibers](https://github.com/eliottcassidy2000/math/commit/2b4146bee9ae07a32d5ba2fb86a61d15e6ef7bd3): the invariant quotient order does not determine the internal fiber. Here pure SCC cycles are at one tier, while the lower-target assignments form a full list-coloring fiber, exactly independent sets in the shared-color gadget.
* [Erdős 600 remote matching plus list-coloring repair](https://github.com/eliottcassidy2000/math/commit/2428948b41c13bf572a1641b7934eda7756ce418): a collision graph on actual old edges allows sharing reserved centers unless a named interaction would close an unwanted triangle. Here the collision graph is literally the old seed induced on source vertices, so no conflict approximation is necessary.

The global challenge is to choose marked seeds, tiers and pure-match reservations providing sufficient lists for the remaining source graph. This gives an independent alternative to partial-pinch collar reduction.
