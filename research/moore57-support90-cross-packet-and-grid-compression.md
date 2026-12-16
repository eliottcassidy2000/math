# A joint read of the two packet charts in the Moore-57 equality case

Conditional on a 90-site mod-five equality word in a degree-57 Moore graph. Use the classes from the [marked packet ledger](https://github.com/eliottcassidy2000/math/blob/6bc0932b0be7cae180af063df15453d935005da8/research/moore57-mod-five-equality-five-packet-edge-budget.md). This compares the two signs on a single set of outside vertices, complementing the [sign-specific cycle Grams](https://github.com/eliottcassidy2000/math/blob/b5e18a762bf5725b0e0972831d57a312e0722dec/research/moore57-support90-packet-gram-local-cycle-fingerprints.md).

Let U,V be the two 45-point support sets and T+,T− their 90 five-packets each. The 2,025 two-packets form a named 45×45 grid H: cell (u,v) touches exactly u and v in the support. Let M and N be the support–five-packet incidence matrices on the two signs, let L be the bipartite adjacency matrix between T+ and T−, and let A_H be adjacency restricted to H. Let R,C be the 45×2,025 row and column indicator matrices of this named grid.

The exact joint identity is
```
R A_H Cᵀ = 32 J + M L Nᵀ.
```
In particular the number of H–H edges directed from row u to column v is between 32 and 42. The surplus above 32 is the number of cross-sign edges between the ten packets at u and ten packets at v. Those edges form a matching: two neighbors of one of those packets cannot both touch the same support site without a four-cycle.

## Count named paths, including those through the support cycles

For u∈U and v∈V put E=(MLNᵀ)_(u,v). The global Moore equation gives A³=57A−56I+56J, so u and v, being distinct and nonadjacent, have exactly 56 length-three paths. Count the possible edges between their first-neighbor sets. The two cycle neighbors of u give exactly two such edges to column v of H, and the cycle neighbors of v give another two to row u of H. No other intermediate edge touching these support-cycle sets is eligible: there is no cross-sign support adjacency and a five-packet only touches support of its own sign.

Between the two five-packet lists there are E edges. For each of the ten packets at u, its unique route of length at most two to v uses either a packet at v or an H cell in column v. It cannot use a support-cycle neighbor or a zero-packet, and it is not adjacent to v. Hence exactly 10−E of the intermediate edges run from a packet at u to column v. The same count applies from row u to a packet at v. All remaining edges go from row u to column v inside H. Their count is 56−4−E−2(10−E)=32+E, as claimed. Row and column sets share the single H cell (u,v), but adjacency has no loop, and the matrix equation counts paths with their orientation.

## What the joint read retains

Write G_+=MMᵀ and G_−=NNᵀ. The sign-specific identities give G_±=11I+J−C_±−C_±², where C_± is cycle adjacency. The eigenvalues of C_± lie in [−2,2], so 11I−C_±−C_±² is positive definite. Thus M and N have full rational row rank, with exact inverse Grams available from the named cycle structures.

The H block therefore recovers exactly the part of L on the two incidence row spaces:
```
P_M L P_N = Mᵀ G_+^(-1) (R A_H Cᵀ−32J) G_−^(-1) N,
P_M = Mᵀ G_+^(-1) M,    P_N = Nᵀ G_−^(-1) N.
```
This is a 2,025-dimensional rational read of an arbitrary 8,100-entry cross-packet operator. The 6,075-dimensional kernel of the linear read is not permission to change entries independently in a graph: actual L is binary and constrained by distances and signs. As easy consistency checks, each row and column surplus sum is divisible by five, and the total surplus is 25 times the cross-packet edge count (hence at most 9,200 by [the 49-edge-per-sign refinement](https://github.com/eliottcassidy2000/abstract-structures/blob/fc7f36aeb5b34aaed383805ba6c02d6abcced111/abstract-concepts/moore57-mod-five-packet-edge-boundary-negative-source-pair-veto.md)).

This keeps both signs attached to the same H addresses, like the joint rather than separately pooled endpoint reads in Gilbreath. It does not eliminate the equality layout or decide the graph's existence.
