# Every changed endpoint needs nine high-contact rows in a fixed-exterior Moore trade

In the conditional saturated inverse problem for a degree-57 Moore graph, remove all common matched pairs between two completions of the *same exterior*. As in [Fermat's trade bound](https://github.com/eliottcassidy2000/math/blob/cd059ef65092330cc82965f4c91aed28a82bbb5e/05-knowledge/results/fermat_moore57_fixed_exterior_trade_at_least_175_20261212.md), a touched row sees t=7,8, or 9 changed pairs. Then **every changed single endpoint support contains at least nine rows with t>=8**. At the still-open 175-pair boundary, combining this with [Parmenides's upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797068082562529?thread_ts=1797042152.319319&cid=C0CR5PHT4LR) leaves only 71, 72, or 73 untouched rows rather than 67 through 73.

## A divisibility test inside a 56-site endpoint support

Fix a changed new endpoint support Q. Its intersections with changed old individual endpoint supports form the [pairwise balanced design](https://github.com/eliottcassidy2000/math/commit/acf34ed8a685b19da8e6d8dff5e2a3b75474ced3) on 56 sites: every pair of sites occurs in exactly one intersection block, and blocks have size at most nine. Every t=7 site is on one size-eight block and six size-nine blocks. Call the other h sites high. All blocks of size at most seven use only high sites. Put an edge in the small-block graph whenever a pair of high sites lies in one of these blocks. For high vertex v write s_v for its degree there, and S=sum s_v.

Suppose h<=8, so s_v<=7. At any high site the numbers B_8,B_9 of incident size-eight and size-nine blocks satisfy 7B_8+8B_9=55−s_v, by counting the other sites of Q. If s_v<=6, the only solution is (1+s_v,6−s_v). If s_v=7, the only solution is (0,6). With u the number of high vertices of degree seven, the total size-eight incidences are 56+S−8u and the size-nine incidences are 336−S+7u. Therefore

    S=0 mod 8,    S−7u=3 mod 9.

For h<=7, u=0 gives S=48 mod 72, impossible since S<=42. For h=8, the list of S=0,8,...,56 forces u=6,2,7,3,8,4,0,5 respectively by the second congruence. Since each degree-seven vertex is universal, S>=u(15−u), eliminating the first six entries. The last entry S=56 is also impossible: a complete graph on eight would have u=8, not 5. The remaining case S=48,u=0 makes every high vertex degree six. Its small-block graph is K_8 minus a perfect matching. At each high site there are seven large-block incidences, so at most two small blocks can be incident (t<=9). Pick a nonadjacent pair in the small-block graph. Each of their six common neighbors would have to lie in the intersection of a small block through the first and a small block through the second; at most four such intersections are possible, each of size at most one. Contradiction. Thus h>=9.

## Consequence at 175 pairs

For r changed pairs there are 2r changed endpoint supports. Counting high sites across these supports gives the exact additional necessary inequality 8n_8+9n_9>=18r, since a row with t high contacts appears in exactly t new endpoint supports. For r=175, the first two incidence moments give n_9=2100−28z and n_8=7z−2n_9, where z counts untouched rows. The new inequality gives z>=71. Together with the independent z<=73 bound, the residual profiles are:

| untouched | t=7 | t=8 | t=9 | high incidences |
|---:|---:|---:|---:|---:|
|71|2344|273|112|3192|
|72|2308|336|84|3444|
|73|2272|399|56|3696|

This is a local design constraint, not a construction or a proof that no 175-pair trade exists. In particular it is distinct from the 84-edge bound for two matchings inside a single graph.
