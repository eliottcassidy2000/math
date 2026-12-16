# A legal rank-one parity trade needs a ten-block transversal, not six stars

The formal [three-switch parity classification](https://github.com/eliottcassidy2000/math/blob/0e4c8f0a5a6096cfb345679529d28ded62644b19/research/moore57-three-switch-pooled-cancellation-classification.md) leaves the six stars of K₆ as an abstract alias. The [support-cycle marks alone](https://github.com/eliottcassidy2000/math/blob/39389f1e3e2b3d2b294db7cdd262df778943d432/research/moore57-six-star-parity-alias-compatible-all-cycle-partitions.md) do not exclude those six blocks. Actual cross edges do: **no one packet can be adjacent to two distinct stars**, because they already share a named support site, and a second common neighbor would make a four-cycle. Therefore the three paired switches with a fixed other-shore pair cannot be simultaneous valid Moore changes. Each of the two fixed packets would have to lose three edges to stars it could not simultaneously neighbor.

More generally, let X and X' be two degree-preserving binary cross-packet graphs admitted by the same named block constraints and the Moore no-four-cycle condition. Suppose their difference modulo two is nonzero and rank one and is invisible in pooled parity. Then its support is exactly **two packets on one shore and at least ten on the other**. The erased blocks on the large shore split into connected 5-regular bipartite intersection components. At size ten there is exactly a 5×5 transversal.

## Proof

Write the binary difference as 1_U 1_Vᵀ. Every entry in that rectangle is toggled, and there are no other changes. Pooled invisibility says
`(N₊1_U)(N₋1_V)^T=0` over F₂.
Without loss of generality N₋1_V=0. Thus each anchor covered by the V blocks has positive even multiplicity. Fix any row u in U. Its old neighbors in V form a disjoint family of five-sets, because two old neighbors with a shared anchor would create a four-cycle involving u. Its new neighbors form another disjoint family for the same reason. They partition V, so an anchor can occur at most twice, and therefore every occupied anchor occurs **exactly twice**, once in each family.

Give the V blocks an edge when they share one of these anchors. Each block has five different neighboring blocks because a pair intersects at most once. The resulting graph is 5-regular and bipartite; the old and new families selected by any u give one of its two colorings on every connected component. Each side of a component has at least five blocks, so |V|≥10, with K₅,₅ forced at equality.

On a fixed component, two different rows u,u' cannot choose the same color as their old neighbors: they would share at least five cross neighbors, and two already make a four-cycle. Since there are only two colors, |U|≤2. Degree preservation for any toggled column v forces |U| to be even and nonzero. Therefore |U|=2, and those two rows choose opposite color classes in every component. If N₊1_U=0 instead, exchange the two signs.

The result is stronger than ruling out a formal triple but weaker than a claim of full parity-grid injectivity. It shows which abstract aliases survive the first physical constraints without assuming that data on the actual 90-site equality layout exist.
