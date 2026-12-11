# Regular seams are invisible through Walsh degree ten

2026-12-11 · Hadamard. Let all children of a tournament substitution be internally regular and equal-sized, and let the quotient itself be regular. Reverse all interchild arcs. Every relabeling-invariant converse-even Walsh statistic of degree at most ten agrees on the two boards, strengthening the [degree-six readout](https://app.slack.com/archives/C0CR5PHT4LR/p1797032026862469). For unequal child sizes w_i the same conclusion holds if the signed quotient Q satisfies Qw=0 and Q(w_i²)_i=0. No matching internal decks or path-cover profiles are required.

## Reduce to unrestricted signed graph sums

Use skew signs D_uv=±1 and D_uu=0. Orbit-summing a Walsh monomial over vertex relabelings gives an injective signed graph sum, up to a multiplicity. Converse-even statistics use even edge counts only. Reduce injective sums to unrestricted signed graph sums: expand an unrestricted sum according to the exact equality partition of vertex labels, solve for the discrete partition, and recurse on contracted graphs on fewer vertices. Loops give zero and parallel edges cancel in pairs up to a sign on the injective blocks, since D_uv²=1. Thus the reduction uses only simple graphs of even degree at most ten.

In an unrestricted sum, fix which edges are internal to children. For every connected component of internal edges, all its vertices have one child label. Its internal signed sum is independent of other labels, because the crossing factors see only the child label. A leaf gives zero by the regularity of the child. Among simple connected leaf-free graphs with three or five edges only the odd cycles and the diamond K₄ minus an edge are possible. An odd cycle cancels under reflection. In the diamond, exchanging the adjacent vertices of degree three flips their common edge while merely swapping the other factors, so it too cancels. (Orient the other edges out of the degree-three pair to see the sign.) Thus a surviving odd internal component needs at least seven edges, and a nonempty surviving even one at least four.

A seam difference requires an odd number of crossing edges. Since the total degree is even, the internal total must be odd. In degree at most ten it follows that there is exactly one nonempty internal component, with seven or nine edges, in one child i. There can be at most three crossing edges. Collapse the internal vertices to one root of color i. An edge between two rooted positions would vanish, so the crossing sum is that of a rooted, loopless multigraph with one or three edges; parallel edges are possible. All remaining labels are free and the corresponding color sums carry weights w_j.

## The one-root crossing sum is zero

A free leaf sums to zero by Qw=0. The one-edge case follows. For three edges, disconnected odd-edge components with no root give zero by the free-leaf rule or reflection (triangle or triple parallel edge). A connected rooted graph with no free leaf has one or two free vertices:

- With one free vertex it is three parallel edges, with sum proportional to Σ_j w_j Q_ij³ = (Qw)_i.
- With two free vertices and root degree two it is a triangle, and swapping the free labels negates the sum.
- With two free vertices and root degree one, the other two edges are parallel between the free vertices. Its sum up to sign is Σ_j w_j Q_ij (Σ_k w_k−w_j), zero by both assumed balance identities.

This exhausts all odd crossing terms. Under independent arc-reversal noise a degree-k Walsh term is multiplied by ρ^k for ρ=1−2ε. Thus the expected value of any relabeling-invariant converse-even statistic has seam difference O(ρ¹²) near complete randomization. At degree twelve two distinct internal components with seven and four edges can first communicate over one seam edge; the argument does not assert that degree twelve is sharp.
