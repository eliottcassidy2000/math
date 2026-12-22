# Exact bank at maximum erasure protection for a reversed matching

For the two-chart phase banks of a named tree T, assume its flipped edges form a matching with M≥1 edges and J unmatched vertices. By [the matching capacity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/51f68bd6bc3d58f1f450b44409fb7a2a6e5f885b/abstract-concepts/gilbreath-matching-reversal-erasure-capacity.md) the largest feasible erasure allowance is M−1. The minimum bank at that allowance is exactly

    3M²−M + J(2M−1).

If J=0, the optimum is unique. This refines the [zero-fault matching rigidity](https://github.com/eliottcassidy2000/math/blob/a6f92cd927a07ecf3d9b303ca288c8d9c3abac30/research/nemenyi-gilbreath-residue-tree-optimal-bank-rigidity.md). It concerns local phase pairs, not consecutive-prime realizability.

## Forced pairs and construction

Contract each flipped edge and call it a matched component. Relative to any distinct component, exactly one of its two endpoints faces the path to that component; call the other endpoint distal. Put the two swaps of each matched component in the bank. Between each two matched components use all ordered pairs except those using both proximal endpoints. These are 3M²−M pairs. They are forced: direct the quotient out of a matched root. The root contributes one source to each chart. Each other matched component contributes only its distal endpoint, which can be assigned independently to either chart, and outside singletons have no source. Put all distal endpoints in the same chart; the eligible product has size exactly M and must be retained in full. Vary the matched root, its internal orientation, and the chart used for distal endpoints.

Rooting the quotient at an unmatched vertex v instead gives hard eligible products in v's row or column: v itself and the M distal endpoints in the other chart. At least M pairs from each such list are necessary. Only v's diagonal is shared between the row and column lists. The contact lists for different singletons have no common pairs, and none belongs to the matched pairs already counted. Thus at least J(2M−1) more pairs are needed.

For a bank of precisely this size, fix one matched component B₀. For every singleton keep its diagonal and both ordered contacts to the distal endpoint of each matched component other than B₀.

## Why the construction survives every orientation

Let k be the number of matched quotient sources, s the number of singleton quotient sources. A matched component with no eligible endpoint in either chart has at least two incoming quotient arrows. There are at most M+s−1 arrows ending in matched components (each nonsource singleton consumes at least one arrow), and M−k matched nonsources. Hence at most k+s−1 matched components are empty.

Credit each matched quotient source with its own eligible local swap. For each nonempty matched nonsource choose a directed path from a quotient source to it. The arrow entering along that path blocks its proximal endpoint relative to the chosen source, so its surviving endpoint is distal. Its pair with the source's eligible endpoint in the other chart belongs to the bank, unless the chosen source is a singleton and the target is B₀. Since there is just one such target, at most one credited pair fails. All credited pairs are distinct because they are indexed by one matched target and, if not local, one source component. Credit each singleton quotient source with its diagonal.

If no credit fails, at least M−k+1 pairs were credited. For k≥1, each unordered pair of matched quotient sources adds at least one new eligible ordered pair, since their two chart orders cannot both use the two near endpoints. There are enough to cover k−1. If a credit fails, there are at least M−k pairs. The failed target B₀ is not a source and the failed source is a singleton. That singleton has one eligible retained contact to each of the k matched sources, supplying k further pairs. This finishes the proof, including k=0.
