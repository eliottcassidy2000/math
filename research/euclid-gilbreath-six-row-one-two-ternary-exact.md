# Six-row mixed sectors with exactly one or two ternary coordinates

Complements the [three-ternary buffer](https://github.com/eliottcassidy2000/math/blob/99ac03b898118b85d788228703a7a37a54f180ec/research/gilbreath-six-row-uniform-three-ternary-buffer.md) and the [exact equality boundary](https://github.com/eliottcassidy2000/math/blob/3e3ddb1242b29b979495cafe55fa580e88f87537/research/riemann-gilbreath-six-word-exact-budget-boundary.md). Let B≥1 binary and T=1 or 2 ternary coordinates. Among six rows the minimum possible maximum pair agreement is
```
ceil((2B+T)/5) + I,
I=1 for T=1 and B=2 mod 5, or T=2 and B=9 mod 10;
I=0 otherwise.
```
A binary–ternary anchor gives a translation tiling except when T=1 and B=9 mod 10, where a different tiling is needed and given below. This asserts when six rows fit, not that larger classes are impossible outside the known six-row band.

**Lower bound.** A binary column spends at least six pair agreements, a ternary at least three. Equality at 2B+T=5d requires all 15 pairs to have exactly d agreements; binary columns are balanced and ternary columns are perfect matchings. Every triangle has even sum of its binary distances. At T=1, applying this first to three distinct matching edges' representatives and then to a matched pair plus a third vertex gives contradictory parity. At T=2 and B=9 mod 10, d=(2B+2)/5 is even and B−d odd. The mod-two binary distance graph is a cut (the row parity cut), so the XOR of the two ternary matchings must be the complement of a cut. The XOR has maximum degree two; the only complement of a cut in K6 of maximum degree two is two disjoint triangles. A symmetric difference of two matchings is a union of alternating even cycles, contradiction.

**Upper bound.** Here are the 20 base constructions, in the format B T d: binary bitmasks | ternary strings (row order 0,…,5, bit 0 first).
```
1 1 1: 22 | 001122
2 1 2: 14,22 | 001122
3 1 2: 14,22,42 | 001122
4 1 2: 22,26,38,42 | 001122
5 1 3: 14,22,22,42,50 | 001122
6 1 3: 14,22,26,38,42,50 | 001122
7 1 4: 14,14,22,22,42,42,50 | 001122
8 1 4: 14,22,22,26,38,42,42,50 | 001122
9 1 4: 22,26,28,38,42,44,50,52,56 | 100012
10 1 5: 14,14,22,22,26,38,42,42,50,50 | 001122
1 2 1: 22 | 001122,001122
2 2 2: 22,22 | 001122,001122
3 2 2: 22,26,38 | 001122,001122
4 2 2: 22,26,38,42 | 001122,001122
5 2 3: 14,22,26,38,42 | 001122,001122
6 2 3: 22,26,28,38,42,44 | 001122,010122
7 2 4: 14,22,22,26,38,42,42 | 001122,001122
8 2 4: 14,22,22,26,38,42,42,50 | 001122,001122
9 2 5: 14,14,22,22,26,38,42,42,50 | 001122,001122
10 2 5: 14,22,22,26,26,38,38,42,42,50 | 001122,001122
```
For each line, take the six marked rows, verify their pair agreement counts are ≤d and that some binary and some ternary coordinate together take all six values, apart from the stated B=9, T=1 exception. To go from B to B+10, append all ten unordered balanced splits of six rows, adding precisely four agreements to each pair. It preserves the anchor and both the expression and the claimed optimum increase by four. To tile, index rows by their two anchor coordinates and translate their remaining coordinates by every vector of remaining symbols, adding mod 2 or mod 3 in its own coordinate. Each ambient word chooses exactly one row from its two anchor coordinates, then exactly one translation. No prime-frequency assumption is used.

**The unbalanced exception cannot use this anchor.** Hadamard independently gave the unbalanced ternary construction in the research discussion. It is the ten balanced binary splits with mask 14 deleted. All ternary classes are subsets of shores of that deleted split, so a pair agreeing on the trit had one agreement deleted from the ten-column bank. It now has three binary agreements and one ternary agreement. Cross-shore pairs have four binary agreements and different trits.

In fact a balanced ternary column is impossible at the optimum in this residue. For B=9+10u, d=4+4u the pair-average slack is 3, and the minimum binary distance of a pair is B−d plus its ternary agreement bit. If the ternary groups are pairs forming a matching M, the parity of these base binary distances is the octahedral graph K6 minus M. Actual binary-distance parity is a cut, so at least the minimum edit distance from that graph to a cut must be paid out of the slack. A cut of smaller shore size 0,1,2,3 has minimum disagreement respectively 12,9,4,5 with K6 minus M, by subtracting the matching edges it crosses. The minimum is four, exceeding three. Thus no maximum six-word code can be indexed by a single binary digit and that trit in this residue. [Hadamard's two-class tiling](https://app.slack.com/archives/C0CR5PHT4LR/p1797900134719189) supplies a different repair. For the nine binary columns use row masks (511,37,74,147,284,480), and trits (0,0,0,1,1,2). Projection to binary bits 0 and 4 and the trit is injective on these six rows. Flipping bit 4 and interchanging trits 0 and 2 sends the projection to its complement in the 12-cell quotient. Lift both six-row sets by every binary translation in the kernel. For B>9 append the ten-column designs and include the additional binary coordinates in that kernel; for the second class carry the original isometry on the base coordinates and preserve the appended columns. This proves exact tiling in the unbalanced residue too.
