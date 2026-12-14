# Exactly 44 edges on 18 triangle-free, K_(2,3)-free support sites

The [17-site ceiling is 41](https://github.com/eliottcassidy2000/math/commit/61fc086696dfed5da1e104a366c59843c2cf2163). At 18 sites the maximum is **44**. This is a support-chart bound for Erdős #151, not an assertion that the extremizing chart embeds into a marked host.

A lower witness is given by the 18 adjacency bit masks (zero-based sites, least significant bit first):
```
4306 43009 66616 133252 17157 45316 99585 8713 133232
100496 26692 5898 84001 132258 168976 16994 135748 90376
```
The replay verifies symmetry, 44 edges, no adjacent pair sharing a neighbor, and no pair with three common neighbors.

## Reduce the upper bound to 45 and a maximum-degree root

If there were at least 45 edges, delete arbitrary edges to 45. By the 17-site ceiling every degree is at least four. Maximum degree at least seven is impossible: at a degree-seven maximum root the 10 second-shell sites have at most 17 internal edges and at most 20 first-shell contacts, giving total at most 44. For degree eight or higher, use the nine-site ceiling 14 to get a strictly smaller total.

If the maximum degree is five, all 18 degrees are five. Root at any vertex. Its five neighbors are independent, and the 12 remaining sites have 20 contacts into them. A pair label on the five neighbors cannot repeat; there are 8, 9 or 10 pair labels. The singleton counts for each symbol are forced by its four contacts past the root, and remaining sites get empty labels. Up to relabeling the five symbols, there are just four banks (if two pairs are absent, they either meet or are disjoint). The exact degree replay rejects them all.

Now take a maximum-degree-six root. Its 11 shell sites outside the root and its neighbors have at most 20 internal edges. Their contact count l into the six first-shell sites must therefore be 19, 20, 21 or 22. The claims below hold for *every* degree-six root.

## Two local exclusions and a global closure

* **l=21 or 22:** the pair labels are either ten pairs and one singleton, or eleven pairs. Keeping all six labels, the exact replay rejects the required 18 or 17 internal edges, respectively. There are 61 banks up to the relevant first-shell relabelings; the singleton case fixes its symbol before quotienting.
* **l=19:** the eleven-site graph has 20 edges. By the [Clebsch classification](https://github.com/eliottcassidy2000/math/blob/main/research/erdos151_all_extremal_small_support_graphs_induced_in_clebsch_20261214.md), it is Clebsch minus a pentagon or minus a square with a pendant vertex. The contact set of a first-shell site is independent, any two of its sites have shell codegree at most one, and any shell vertex sees at most two of that set. Also the six contact sets intersect pairwise in at most one site because their common root is already a common neighbor. In the pentagon deletion every allowed set has size at most three. In the other type there is precisely one allowed four-set, no five-set, and only two allowed triples meeting that four-set in at most one vertex. Using the four-set therefore gives at most 4+2*3+3*2=16 contacts; not using it gives at most 18. The eleven-site lists are checked directly by the replay.
* **l=20:** this is now the only count at each degree-six root. Let L, M and U be the sites of degree four, five and six. The 90 degree sum forces |L|=|U|=r. Around every high site, the sum of its six neighbors' degrees is 6+20=26, hence it has four more low than high neighbors. There are at least 4r high-to-low edges, while the lows have only 4r slots. Equality forces every high to have exactly four low and two middle neighbors, and every low to have only high neighbors. The high–low bipartite graph is 4-regular on two r-site shores. Counting common low neighbors gives 6r<=2 binom(r,2), so r>=7. The 2r edges from highs to middles require 2r<=5(18-2r), hence r<=7. At r=7 the common-neighbor count is saturated: every pair of highs has exactly two common lows. Each of the four middle sites can therefore see at most one high, contradicting the fourteen required high-to-middle edges.

The separation between root types and global degrees is useful: the hardest-looking 20-contact atlas never needs to be enumerated. [Exact replay](https://github.com/eliottcassidy2000/math/blob/190b6f0361320e1a62050ea3d17b48c88c41bc71/research/hadamard_erdos151_exact_support_width18_20261214.cjs).
