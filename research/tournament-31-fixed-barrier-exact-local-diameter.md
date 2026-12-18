# The fixed-barrier capacity bound is an exact local diameter

Fix the progression-covered pair vertices in an odd majority decoder, with at least one barrier on each cycle under study. Their complementary gaps have positive lengths v_1,…,v_g in pair vertices. Allow incoming ports to be placed at arbitrary available pair vertices (ignoring the other clocks), with the **number of incoming ports held equal** between the two compared states. The exact largest number of old outgoing mixed triangles replaced on these gaps is

    floor((sum_i (v_i−1))/2).

The maximum ranges over all equal-count pairs, not over two states with a prescribed numerical incoming count. The result sharpens the [stable-gap counting bound](https://github.com/eliottcassidy2000/math/blob/7c7457d289d2d278f0be6cf381b45d7f2ee07ea8/research/tournament-31-mixed-cycle-port-dependence-stable-gap-factorization.md) for each fixed gap profile in this local sense. It does not assert that the [named long-clock upper bound of 11](https://github.com/eliottcassidy2000/math/blob/e6b25e38fb1a0fbd0bbbf47b397cfe2ba1b5ec57/research/tournament-31-long-clock-gap-and-batch-transport-cutoff.md) is attained by a physical progression packing with ports supplied by the other clocks.

## Attainment by alternating all but possibly one edge

Any matching on the gaps is permitted in the local model: declare precisely its unmatched available vertices incoming ports. Two equal-size matchings give the same number of ports. Their symmetric difference is bounded by the number E=sum(v_i−1) of gap edges, and its size is even, proving the upper bound.

On each path, split its edges into the alternating odd and even positions, assigning one class to each matching. Paths of even edge length have no difference in sizes. Paths of odd edge length contribute either +1 or −1, by choosing which alternating class belongs to the first matching. If the number of odd-edge paths is even, balance the signs; every gap edge is then used exactly once across the two matchings. If this number is odd, drop an end edge in one odd-edge path and alternate on the residual even-length path. Balance the other odd paths. Now all but one gap edge is used exactly once. In either case exactly floor(E/2) edges are removed and as many inserted. The total number of incoming ports in this witness is g when E is even and g+1 otherwise, because 2 floor(E/2) available vertices are matched in each state.

A related exact counting readout is immediate. For a prescribed number p of incoming ports, put k=(sum v_i−p)/2; negative or nonintegral k gives zero states. The number of feasible physical port sets is the coefficient of z^k in

    product_i [ sum_(j=0)^floor(v_i/2) binom(v_i−j,j) z^j ].

A path matching of j edges is an increasing set of j nonadjacent edge starts; subtract 0,1,…,j−1 from the starts to get the binomial count. Each matching corresponds to its unmatched vertices and is recovered uniquely from them by the even-run decoder. This is a direct way to compute a physical footprint census after the named progressions are pinned, rather than reusing the unrestricted odd-cycle matching polynomial.
