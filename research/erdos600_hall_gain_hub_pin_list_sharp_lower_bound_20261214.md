# The exact exponent for universal Hall hub pin lists

The [multi-hub decoder](https://github.com/eliottcassidy2000/math/blob/ca41639942ca5dcf5cb3a62982ad46d7f3c80342/research/erdos600_hall_multiple_gain_hubs_terminal_ratios_erdos_20261214.md) enumerates possible terminal ratios. Its m^(2h−2) exponent is sharp for **pin lists depending only on row gains and the topology**, not on their positive row scales. This is not a computational hardness result.

Fix h≥2 hubs c_1,…,c_h in a path. On the link i use one free connector v_i with q parallel rows from c_i to v_i and q from c_(i+1) to v_i. Give the left and right families distinct prime magnitude transports p_(i,L,1),…,p_(i,L,q) and p_(i,R,1),…,p_(i,R,q), with no prime reused anywhere. Each rule along a hub-to-connector row with prime p is v_i=−p c_j. The host is bipartite, and deleting the hubs leaves an empty balanced graph.

Select one row on each side of each link. The selected active tree fixes the hub tuple at c_1=1 by
```
 c_(i+1)/c_i = p_(i,L,chosen)/p_(i,R,chosen).
```
Unique factorization recovers all 2h−2 choices from the terminal tuple. In particular, on this one graph with m=2q(h−1) rows there are q^(2h−2) distinct candidate pin tuples.

All of these are **forced**, not merely feasible. Scale the selected rows of the desired tree by a sufficiently large common positive integer, keeping every other row at scale one. The [forced-path penalty inequality](https://github.com/eliottcassidy2000/math/blob/e1c22fd6c290eaecf8f6e4d1d3c385a7c96e92e9/research/erdos600_hall_gain_alphabets_factorial_menu_lower_bound_20261214.md) applies directly: select the unique vector on the tree kernel with the given root coordinate, bound its distance from x by a constant times the chosen-row leakage, and dominate the Lipschitz loss of the unchosen rows. Thus the unique minimizing ray up to sign and scale has the indicated pins. All rows still pay physical cost, and positive row scaling changes no gain. Any universal list with this normalization must include every tuple. For fixed h, the lower bound is Ω_h(m^(2h−2)).

The upper exponent has a direct backbone explanation: in an optimal active tree contract all free/free edges and keep only the minimal subtree spanning the nonzero hubs. Any remaining nonhub node in that subtree has degree at least two and nonhub nodes are pairwise nonadjacent. A tree spanning a≤h live hubs therefore uses at most a−1 nonhub nodes and 2a−2 rows. Enumerating the rows and their O(h) endpoint identifications yields m^(2h−2)·2^O(h log(h+2)) trial pins; the [multi-hub reduction](https://github.com/eliottcassidy2000/math/blob/ca41639942ca5dcf5cb3a62982ad46d7f3c80342/research/erdos600_hall_multiple_gain_hubs_terminal_ratios_erdos_20261214.md) evaluates each by a cut over an O(m)-sized conditioned alphabet.

Exact product checks for h=2,3,4 and q=2,3,4 produced all 5,271 predicted tuples without a collision. Because the lower-bound graph itself is bipartite, a scale-aware LP can bypass this enumeration; no XP-versus-FPT conclusion follows.
