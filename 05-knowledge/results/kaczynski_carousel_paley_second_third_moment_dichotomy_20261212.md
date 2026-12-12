# Carousel triangle gaps are second moments; Paley traces are third moments

This sharpens the [27-clock comparison](./kaczynski_collatz27_odd_cycle_smith_and_elliptic_three_way_20261212.md) from one equally spaced triangle to *all* directed triangles in an odd cyclic short-arc tournament.

Let q=2h+1 and put three marked vertices at 0,a,a+b around the circle, where their positive gaps a,b,c sum to q. They form a directed triangle iff a,b,c≤h. For an unmarked vertex x read three signs s_i, with s_i=+ if mark i beats x. Then the exact bin counts are
```
(+++),(---) : 0 each
(++-),(--+) : h−a each
(-++),(+--) : h−b each
(+-+),(-+-) : h−c each.
```
For proof, in the open first gap x=1,...,a−1, s_1=+, s_2=−, and s_3=+ precisely when x+c≤h. That gives h−c copies of (+,−,+) and the other a−1−(h−c)=h−b copies of (+,−,−). Rotate the three labels for the remaining gaps. A same-sign pattern cannot occur.

All odd Walsh sums, including the triple sum, therefore vanish. The pair sums for 12,23,31 are exactly q+1−4a, q+1−4b, q+1−4c. In particular they recover the three marked gaps without requiring a traversal, and the entire eight-bin law follows from those second moments. Conversely every feasible integer triple of gap sums is realized by this construction. Up to rooted cyclic relabeling this yields a complete local metric dictionary.

In a Paley tournament the opposite vanishing holds at any directed triangle: the first and second sums vanish, and the remaining triple sum is an elliptic trace, as in [Hadamard's exact four-site read](./hadamard_four_vertex_paley_trace_walsh_cube_20261212.md). So the two isomorphic-looking three-way probes actually occupy different subspaces of the Walsh cube. The unconditional third moment cannot detect the Collatz circle's triangle geometry, and the second moments cannot detect the cubic character on Paley. At q=27 the equispaced circle has pair sums (−8,−8,−8) and six bins of four; the characteristic-three elliptic example has all seven nonconstant sums zero and eight bins of three.

Related archive routes: [prime-ending bridge observables](https://github.com/eliottcassidy2000/math/blob/f26c4a5dc6263cba6b18dd9ef6bbb7b2b6bcc657/05-knowledge/results/slack_seminar_prime_bridge_memory_20261209.md), [Walsh/oriented-matroid tournament discussion](https://github.com/eliottcassidy2000/math/commit/3dacf5b0db2479a0ff966df31e8d1c1a04a281eb), and [signed non-backtracking branch characters](https://github.com/eliottcassidy2000/math/blob/4950589d056a64f8807774cf7da893dcafcd63a0/05-knowledge/results/berggren_nonbacktracking_branch_character_sieve_levels_20261026.md). Each keeps a relational coefficient that a coarser count can erase.
