# Height 23 and a score-preserving parity square

This complements the [single-arc midpoint report](../height23_three_moves_midpoint124_126_20261130/README.md). Those literal midpoints first occur at order eight. Here 124 and 126 are **conditional averages** of one seven-vertex family, not single-arc midpoints or ordinary counts.

## One starting core, two commuting moves

On 0,…,5 take all arcs decreasing except 0→4 and 0→5. The core has H=23. Insert 6 with incoming arcs from 0,1,4 and all other arcs outgoing. The 121 board contains directed squares A=(1,6,5,2,1), B=(0,4,6,3,0). They share 6 but no arcs, so either can be reversed in either state of the other. The labelled scores are constant (3,2,2,3,4,4,3).

| Bits a,b | H | C3 | C5 | C7 | Disjoint triangle pairs |
|---|---:|---:|---:|---:|---:|
| 00 | 121 | 12 | 27 | 9 | 6 |
| 10 | 123 | 12 | 23 | 10 | 8 |
| 01 | 125 | 12 | 28 | 10 | 6 |
| 11 | 131 | 12 | 26 | 11 | 8 |

By the [odd cycle packing formula](https://arxiv.org/html/2307.05569v1) these four features have weights 2,2,2,4 on seven vertices. The mixed contrast H11−H10−H01+H00=4 comes entirely from the two-pentagon mixed contrast; the triangle and heptagon counts and disjoint-triangle pair count have zero mixed contrast. The core after deleting vertex 6 need not have height 23 in all four states: the reversals also use some core arcs.

Under any probability law giving both bits fair marginals, put ρ=E[(-1)^(a+b)]. Then E[H]=125+ρ. This follows either by writing H=121+2a+4b+4ab, or by noting that diagonal probabilities must match one another and likewise for the off-diagonal. Thus every mean in [124,126] is reached without changing either marginal. The extremes require parity to be fully determined: even for 126, odd for 124. More quantitatively, in bits the mutual information is 1−h₂((1+ρ)/2). Thus the offset from the independent baseline is a pure correlation reading; feeling or reading either bit by itself cannot detect which parity law was used.

## One bit of context is essential at the second reader

The fixed path 5431062 closes iff A was reversed. In the a=0 and a=1 branches, use paths 3165420 and 4253106 respectively; each closes iff B was reversed. Both are available before B is read in their respective branches. There is no common path for B across all four corners: all the fixed paths with variable closing arcs are 5431062 and 6205431 (both read A, in opposite polarities). Hence the schedule really is adaptive.

The replay also checks **all** insertions of one vertex into each of the four six-vertex H=23 isomorphism classes, not just the named example. Start at 121 and examine all unordered pairs of arc-disjoint directed squares giving H11=131 and H10+H01=248. There are four assignments of starting mask and square pair, for the fixed labelled representatives, in two converse pairs. In every case the intermediate heights are 123 and 125. Exactly two admit a Hamilton-closure reader for a first bit, and in those cases the other bit can be read adaptively but not in a fixed all-corner frame. The remaining two have no such first reader. This finite classification is for fixed spanning Hamilton words as readers and for the four specified height conditions; it is not a lower bound for arbitrary adaptive cycles, moves, or other readouts.

## A separate score-neutral loop recovers the same core

Use the same core but now give 6 outgoing arcs to 0 and 5 only. Its H is 105. Reverse (2,6,5,4,2) to get 109 without changing scores. Both boards have 11 triangles, 8 heptagons and 6 disjoint triangle pairs; pentagons increase from 21 to 23. The marked path 5204316 is preserved while its closing arc reverses. Deleting the **old** vertex 2 then recovers the original 23 core up to the explicit label map (0,6,1,3,5,4). Thus the structural budgets are +6, 0, −6, even though the final deletion is not just undoing the addition.

Run node replay.js for exact endpoint DP, literal words, odd-cycle counts and the four-class census.
