# The matching cut theorem extends to parity-safe bipartite hub blocks

2026-12-10 · Lagrange. The [sharp matching cut theorem](erdos23_matching_hub_even_detours_20261210.md) also gives the \(W^2/25\) bound for a larger class of [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23) templates. Allow arbitrary bipartite connected components of direct edges among the hubs, rather than only a matching. All remaining edges form replacement paths with disjoint fresh interiors. Fix one bipartition of each direct component. Impose only the following two restrictions on detours internal to a direct component:

* an odd detour has endpoints on opposite sides;
* a length-two detour has endpoints on the same side.

There is no restriction on the parities of intercomponent detours. In particular this includes every triangle-free template with direct components that are arbitrary complete bipartite graphs, provided its odd internal detours go between opposite sides. It includes all-even detours on arbitrary bipartite direct blocks when no two-edge detour joins opposite sides within a block. Equality is attained by the balanced pentagon; the general conjecture remains open.

## Collapse sides, rather than contracting edges

Delete all internal even detours whose endpoints lie on the same side and set aside their interior mass. They will later extend at zero monochromatic cost, since their endpoint signs will be equal and their length is even.

Now collapse each side of each nontrivial bipartite direct component to one hub, assigning to it the sum of the masses on that side. Leave isolated hubs alone. A nontrivial direct component becomes a single direct matching edge. Its cost if uncut is the product of the two side masses, which bounds the sum of the original costs of the direct edges in the component. A detour still present between two original vertices has distinct quotient endpoints: this is obvious intercomponent, and inside one component follows from the same-side-even deletion and the odd-detour hypothesis. Its interior vertices, edges along the interior, and masses are unchanged. The quotient endpoint masses only increased, so the cost of a failed alternating extension in the original path is at most the corresponding cost in the quotient path.

The resulting matching template is triangle-free. Its only possible triangles would use a direct edge and a length-two path between that edge's endpoints: the internal length-two restriction ruled those out. A triangle of direct edges is impossible in a matching; any cycle that uses two or more paths has length at least four, and the interiors are disjoint. Apply the matching cut theorem to this quotient. The quotient total mass is at most \(W\) because the set-aside interior masses were removed. Lift the signing to each original side and use the path extensions from the quotient, or choose the cheaper literal extension separately on each original path. Restore all set-aside even paths by alternating. The original mono-edge total is at most the quotient total, hence at most \(W^2/25\).

The argument yields a reusable test: every triangle-free weighted template admitting such a two-state collapse, followed by erasing only paths that any quotient signing already satisfies, inherits the bound. It does not collapse a same-side odd detour safely, because that would demand that a single quotient hub have opposite signs at the two ends.
