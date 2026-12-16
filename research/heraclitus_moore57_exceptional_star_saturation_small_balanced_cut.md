# Saturation of the exceptional-star bound disconnects the double-32 seam

This is a refinement of [the two-bit cycle lift](https://github.com/eliottcassidy2000/math/blob/e91c1a82a78d90c45aa54c2216e2b0f506ad353d/research/moore57-double32-binary-kernel-cycle-lift.md) for the six-six branch of the conditional 4+24 norm-120 packet. It concerns each of the connected cubic deficiency components on 32 sites independently. It is not an exclusion of the whole chart.

Use the mod-four signs and magnitude bits of that note. Write E for the vertices isolated in the retained cycle graph (the exceptional stars), N for the magnitude-one sites, and n=|N|. The complement of E is covered by retained cycles, with one leftover edge at each regular site. On a mixed cycle no bit can be isolated; the leftover edge changes the bit exactly at the endpoints of the runs. At each exceptional site the closed star contains exactly one magnitude-three site. The star count gives |E∩N|=3|E|/4.

## Endpoint equality cannot occur

If 3|E|=4n, all magnitude-one sites lie in E. An exceptional magnitude-three site has all three neighbors in N, and therefore no such edge leaves E. An exceptional magnitude-one vertex has two magnitude-one neighbors and precisely one magnitude-three neighbor. The 3|E|/4 available edges from the exceptional magnitude-three sites are all internal, and already supply the unique magnitude-three neighbor to every exceptional magnitude-one vertex. So no edge leaves E, contrary to connectivity (E is a nonempty proper subset). In particular:
- at λ=−1, n=12 and |E|≤12, not 16;
- at λ=+1, n=18 and |E|≤20, not 24.

## The next-largest case is a balanced cut of size two or four

At either next endpoint (12 or 20), there are precisely three regular magnitude-one sites. They are one run of length three on a mixed retained cycle, or an entire constant retained triangle, because two distinct runs would require at least four sites. For λ=−1 retained cycles alternate residue signs, hence the triangle case is impossible.

Let q count leftover edges from exceptional magnitude-three sites to regular magnitude-one sites. There are equally many from exceptional magnitude-one sites to regular magnitude-three sites: count the internal exceptional edges between opposite magnitudes once at either end, using 3|E\N|=|E∩N|. Write t for edges from exceptional to regular sites both of magnitude one. Then the size of the E cut is 2q+t, with t even since |E| is a multiple of four and the graph is cubic. In the mixed-run case at most its two endpoints can contribute to q and at most its one interior site can contribute to t. Thus t=0 and q∈{1,2}. In the triangle case q=0 and t≤3, so connectedness forces t=2.

Finally each pair of named fibers carries a perfect deficiency matching, by [the pinned permutation model](https://github.com/eliottcassidy2000/math/blob/c9aac0085691c276a1c5bf193cf69b7a6f8ad16c/research/moore57-norm120-double32-pinned-permutation-block.md). If the four occupancies of E are k_i, the cut has at least Σ_(i<j)|k_i−k_j| edges. When their sum is divisible by four, any nonconstant integer four-tuple has total distance at least 6: for sorted values the distance is 3(k_4−k_1)+(k_3−k_2), and a range of one cannot have integral mean unless all are equal. So E uses exactly three sites in every fiber at λ=−1 or five in every fiber at λ=+1. Each pairwise cut count is even, since its two fiber occupancies agree. A two-edge cut therefore uses just one fiber pair; a four-edge cut uses one pair twice or two pairs once (measuring in pairs of edges).

This gives a fast structural filter before enumerating magnitude runs. If the named deficiency graph has no balanced cut of size at most four with these occupancies, tighten the corresponding exceptional bound again: 8 at λ=−1, 16 at λ=+1. No claim is made that every deficiency graph here passes that additional cut test.
