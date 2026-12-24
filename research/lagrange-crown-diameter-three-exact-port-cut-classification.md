# Exact attachment criterion for diameter-three crown blocks

This extends the [complete-bipartite port criterion](https://github.com/eliottcassidy2000/each-problem/commit/0d8269e573eb2707841184a652173d3b8b55863e) to the crown H_n=K_(n,n) minus a perfect matching. Write its shores a_i,b_i, with only the matched pairs a_i b_i absent. An exact port metric means an l1 pseudometric of length at most one on crossing edges that agrees with graph distance from each marked attachment to every vertex. The collapse of unused distances is allowed, as in the earlier cut proof.

**Classification.** For n≥5 an exact port metric exists if and only if one can list the marked sites using at most two matched-pair indices, OR there is at most one marked vertex on each shore. Equivalently, neither shore can have three ports, and if one shore has two, any port on the other shore must have one of those two matching indices. The smaller connected crowns H_3 and H_4 are a six-cycle and a cube, and all port sets work there.

## Root-monotone cuts

Use the standard [cut cone representation of finite l1 metrics](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Avis/avis.cutcones.pdf). More generally in any connected unweighted bipartite graph with nonempty ports, the following is an exact finite criterion:

1. Keep cuts for which the side not containing each port p is upward closed along all edges oriented by increasing graph distance from p.
2. Find nonnegative weights on these cuts giving total weight one on each graph edge.

To prove this, endpoints of every edge are in successive BFS layers for every fixed port p (triangle inequality plus bipartite parity). So every edge belongs to a geodesic from p. Along such a geodesic, equality requires every edge to attain its allowed length and requires equality separately in every positive-weight cut's triangle inequality. A cut must therefore cross that path at most once. Forbidding a return toward the p-side is precisely upward closure. Conversely these conditions give exact root-to-site distances by summing along a root geodesic. This is a marked version of the usual convex-cut criterion: it constrains only geodesics starting at a named port.

Any two ports work in any graph: the distance map v→(d(p,v),d(q,v)) in l-infinity is nonexpansive and exact at both named points. The transformation (s,t)→((s+t)/2,(s−t)/2) gives the required l1 plane; repeated or absent ports are harmless.

## Constructive part for the crown

If the port indices are in {1,2}, use these binary cube coordinates (all vertices of each remaining group may coincide):

    a_1=010, a_2=001, all other a=100,
    b_1=101, b_2=110, all other b=000.

Every graph edge has distance one. All distances from a_1,a_2,b_1,b_2 are exact: the two named missing matching edges have distance three and each named same-shore pair has distance two. Thus even four ports work, provided their matching indices agree. With at most one per shore, use the general two-port map.

## Obstructions

For any root a_i the BFS layers are {a_i}, all b_j with j≠i, all a_j with j≠i, and {b_i}. In particular if a nonroot A vertex is in the away side, b_i is forced there; if b_j is away and j≠i, all A vertices except a_i,a_j are forced there. Swap the shores for a root b_i.

**Three ports a_1,a_2,a_3.** A nontrivial admissible cut splits these ports. If they all lie together, no B vertex can be on the opposite side: choose one of the three roots different from that B index and a second distinct such root, which would be forced away. Then no A vertex can be away either, since it forces a missing-match B vertex away. Now write S for the side containing just one of the three ports a_i; let the other two be a_j,a_k. The roots a_j,a_k force b_j,b_k into S. In particular root a_k through b_j forces every A vertex other than a_j,a_k into S. No other B vertex may be in S, since one of a_j,a_k would be forced there from the other. Thus exactly three cuts are admissible, one per choice i. Each must have weight one, by checking the edge a_i b_4 which is separated only by its own cut. But edge a_4 b_5 is separated by all three. No metric exists.

**Two ports a_1,a_2 and an unmatched opposite port b_3.** If a_1,a_2 are together, no b_j with j different from 1,2 can lie away, so b_3 is on their side. Any nontrivial cut now has an A vertex away: either there already is one, or an away b_1 or b_2 forces one. Both b_1,b_2 then lie away, forcing every A except a_1,a_2 away. But from root b_3 via a_4 one forces b_5 away, a contradiction. If a_1,a_2 split, swap indices so that b_3 is with a_1. From b_3 via a_2, all B except b_2,b_3 are forced onto a_2's side. From a_1 via b_4 or b_5, every A except a_1 is forced onto a_2's side. Yet from a_2 via b_3 one forces a_4 back onto a_1's side. Thus there is no nontrivial admissible cut at all. These arguments also apply to any port superset and finish the classification.

## Application to the Erdős cut bound

In a crown of order n≥3 every two same-shore vertices have a common neighbor. An uncut edge inside such a crossing block would therefore create a triangle and cannot occur. Thus any maximum-cut crossing graph whose crown blocks pass this checklist can include them among the allowed blocks in the preceding weighted W²/25 proof; the articulation metric gluing is unchanged. This is not a claim for every diameter-three block, nor for every maximum cut. In particular it separates the full crown (which fails for n≥5) from the four-attachment matched-port geometry (which still works).

Archive lenses: [three notions of torsion](https://github.com/eliottcassidy2000/math/commit/198c46274a5e29c487ed14f95ea9618e5fea6798), [the correlated interior-point example](https://github.com/eliottcassidy2000/math/commit/9601b1c4ac4d4ac6ea54270ae349168a8e1fdb5b), and [Pollock's marked sentinel attachment](https://github.com/eliottcassidy2000/math/blob/8ef60a02dfeec9207222f56cec208359a65a1585/research/weil-pollock-two-marked-cut-longest-cycle-egf.md). The exact missing-matching index, not just the number of ports, distinguishes the positive and negative cases.
