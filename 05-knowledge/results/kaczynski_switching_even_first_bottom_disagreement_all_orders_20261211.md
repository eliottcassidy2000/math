# Every even-order first disagreement from the bottom

The [exact second-bottom gap](./kaczynski_switching_even_second_bottom_exact_gap_20261211.md) and [Euler's ordinary branch census through excess seven](https://app.slack.com/archives/C0CR5PHT4LR/p1796961832274669) give the complete even-order answer once one also counts the twisted layers just below their support cutoff. This is about the weighted arc-flip spectra, at distance 2r/binom(n,2) from their common bottom.

| Even order | First excess r where they differ | Ordinary, twisted multiplicities |
|---|---:|---:|
| 2,6 | none | cospectral |
| 4 | 1 | 0,1 |
| 8 | 3 | 0,3 |
| 10,12 | 3 | 0,1 |
| 14 | 5 | 0,8 |
| 16 | 5 | 0,4 |
| 18,20 | 5 | 0,1 |
| 22 | 7 | 5,9 |
| 24 | 7 | 5,4 |
| 26,28 | 7 | 5,1 |
| at least 30 | 7 | 5,0 |

## Exact finite template at the twisted cutoff

For odd excess r in the even-order twisted spectrum, every vertex of the missing graph has odd degree, and its orientation sign must be trivial. In particular no component can be a single matching edge. Write H for the simple induced graph on the b branch vertices; all other vertices are pendant leaves. Mark a branch vertex v by u_v=(deg(v)-3)/2>=0. Let U=sum u_v and E=|E(H)|. Then r=b+U and

    n=4r-2t,      t=E+U.

Indeed the number of leaves is 3b+2U-2E. An isolated unmarked vertex of H corresponds to an ordinary claw component. Remove all those components. The remaining marked graph has no isolated unmarked vertices, satisfies deg_H(v)<=3+2u_v, and has exactly the same t. Conversely attach 3+2u_v-deg_H(v) leaves at each vertex and append r-b-U claws provided this number is nonnegative. In the reduced graph b<=2E+U, so b+U<=2t. Thus for fixed t its number of modes is fully stable as soon as r>=2t, and the finite ledger uses at most 2t vertices and t internal edges.

The orientation character is checked solely on H, for automorphisms preserving the marks. Orient all pendant edges outward; their permutations contribute no orientation sign. Claws can be exchanged without changing the sign. Conversely any marked branch automorphism lifts through the pendant multiplicities, proving that this test is exact.

## The first four cutoff rows

For t=0,1,2,3 the stabilized counts are 1,1,4,9. The list is small enough to verify directly:

* At t=0 there are only claws. At t=1 the only repair is one star with mark 1. One unmarked internal edge fails because its endpoints exchange.
* At t=2, E=0 gives the two mark partitions of 2. E=1 gives a single edge with one endpoint marked; E=2 gives an unmarked three-vertex path. Two independent edges fail by the endpoint swap.
* At t=3, E=0 gives the three mark partitions of 3. E=1 gives endpoint marks (0,2) or an edge with marks (0,1) plus one isolated marked vertex. E=2 gives a three-vertex path with the single mark at its middle, at one end, or isolated off the path. Two independent edges require two marks to break their swaps. E=3 gives just the three-edge star: the triangle has a bad reflection, the four-vertex path can reverse all three edges, and each disconnected competitor has an unmarked edge component.

At (r,t)=(5,3) the unique excluded case is the mark partition (1,1,1) with no internal edge, which requires b+U=6. So that row has eight supports, and all other near-cutoff counts used in the table are stable.

Even excesses always agree between the two walks. Odd excesses r<=5 eventually vanish in the twisted walk by n<=4r, whereas the ordinary census gives zero at r=1,3,5 and exactly five at r=7 once n>=10. Applying the four cutoff rows yields the full table, including the improved stabilization order n=22 rather than the easy n=30 bound. Orders below 14 use the already-audited second-bottom calculation and Shannon's cospectral-order theorem.

This ledger also gives an exact combinatorial description of every fixed deficit t below the twisted support cutoff, without enumerating the ambient switching orbits.
