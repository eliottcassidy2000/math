# Six-row mixed sectors with exactly one or two ternary coordinates

Complements the [three-ternary buffer](https://github.com/eliottcassidy2000/math/blob/99ac03b898118b85d788228703a7a37a54f180ec/research/gilbreath-six-row-uniform-three-ternary-buffer.md) and the [exact equality boundary](https://github.com/eliottcassidy2000/math/blob/3e3ddb1242b29b979495cafe55fa580e88f87537/research/riemann-gilbreath-six-word-exact-budget-boundary.md). Let B≥1 binary and T=1 or 2 ternary coordinates. Among six rows the minimum possible maximum pair agreement is
```
ceil((2B+T)/5) + I,
I=1 for T=1 and B=2 mod 5, or T=2 and B=9 mod 10;
I=0 otherwise.
```
In every case a binary–ternary anchor names all six rows, so translates tile the sector. This asserts when six rows fit, not that larger classes are impossible outside the known six-row band.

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
9 1 5: 14,14,22,22,22,42,42,50,50 | 001122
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
For each line, take the six marked rows, verify their pair agreement counts are ≤d and that some binary and some ternary coordinate together take all six values. To go from B to B+10, append all ten unordered balanced splits of six rows, adding precisely four agreements to each pair. It preserves the anchor and both the expression and the claimed optimum increase by four. To tile, index rows by their two anchor coordinates and translate their remaining coordinates by every vector of remaining symbols, adding mod 2 or mod 3 in its own coordinate. Each ambient word chooses exactly one row from its two anchor coordinates, then exactly one translation. No prime-frequency assumption is used.
