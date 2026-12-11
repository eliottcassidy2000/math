# An exact diamond threshold and unique core for each tight Hamilton channel

The [triangular channel budget](./kaczynski_diamond_budget_exact_anchored_hamilton_growth_base_20261211.md) has a rigid equality case. Let the target anchor-normalized growth base be s=m+1, with m>=1, and let k=binom(m+1,2). In the fixed sparse-core regime, the least diamond count at sufficiently large n for a channel of base at least s is exactly

    k(n-3) - 4 binom(m+1,3).

At this threshold the only nontrivial core, before normalizing at the marked anchor, is the interleaved core

    O_1,I_1,O_2,I_2,...,O_m,I_m

on transitive non-anchor vertices, with each I_i beating the anchor and each O_i beaten by the anchor. For m>=2 its center is the only mark that attains the channel. The top-slot coefficient there is m!, so the leading marked Hamilton count is

    m! (m+1)^(n-2m-1).

These claims allow free cyclic positioning of the fixed core among the ordinal spectator blocks and relabeling. They concern source normalizations at one mark, not arbitrary cuts or Chan-Pak.

## Equality among the matched seam witnesses

The proof of the channel upper bound assigns to s nonempty outside runs a matching of m original arcs O_i->I_i in the marked strong block. These give m cyclic triangles through the anchor. For any two matched pairs, let b be the number of the two possible cross arcs O_i->I_j, O_j->I_i. If b=2, we already have two further triangles through the anchor. If b=0, there are *two* further triangles without the anchor: the orientation of O_i with O_j produces one using both O endpoints and the matched I of the head; the orientation of I_i with I_j produces one using both I endpoints and the matched O of the tail. They are distinct. If b=1, there is at least one extra triangle through the anchor. Every contribution is confined to its own pair of indices.

At equality k all pairs therefore have b=1 and there are no triangles away from the anchor, or involving any other vertex. In particular the matched endpoints are transitive without the anchor. In that order O_i precedes I_i. An overlap or nesting between two intervals [O_i,I_i], [O_j,I_j] would give both cross arcs; disjoint intervals give exactly one. Hence the intervals are all disjoint, yielding the stated interleaving on the matched endpoints. A vertex outside the 2m+1 used vertices cannot lie in a nontrivial strong component, since every vertex of a strong tournament belongs to a cyclic triangle (otherwise its inneighbors dominate its outneighbors and there is no return path through it). Thus every other block is a singleton.

Now the triangle stars from a spectator anchor are indexed by the triangular bipartite incidence O_i->I_j for i<=j. The degrees on each side are 1,...,m, so the number of intersecting pairs of stars is

    2 sum_{j=1}^m binom(j,2) = 2 binom(m+1,3).

No four-set can contain three chosen stars, so the XOR weight is the displayed threshold. For sufficiently large n, any candidate below this threshold lies in the k-sparse band, and the slot bound forces at least k triangles; the equality analysis then forces exactly this weight. This proves minimality and the rigid core assertion.

## The number of top-slot arrangements

At equality, s=m+1 outside slots force m disjoint I->O internal seams in the source-normalized core. There are exactly 2m non-anchor internal vertices, so these seams use all of them. The triangular O-to-I incidence has a unique perfect matching, the diagonal: the last O forces the last I, and induction strips them off. Hence each seam pairs I_i with O_i. Their order among slots can be any permutation of the m matched pairs. Leading and trailing outside slots must both be used, as are the slots between seam pairs. This gives exactly m! core arrangements opening all m+1 slots. For each arrangement, surjections of the singleton spectators supply the leading exponential term; smaller slot counts have base at most m. For m>=2 the original triangles have only the central anchor in their common intersection, so the same equality argument cannot apply at another mark.

The first instances are one cyclic triangle at n-3 diamonds and the rooted five-vertex overlap-path core at 3n-13 diamonds. The first genuinely quaternary channel costs 6n-34 diamonds and has top-slot factor 6.
