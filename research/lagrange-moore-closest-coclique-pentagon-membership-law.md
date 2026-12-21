# A closest-coclique pentagon has a rigid membership census

Conditional on a degree-57 Moore graph with maximum cocliques of size 400, join two such cocliques at intersection 343. Use [Cauchy's 295 intersection law](https://github.com/eliottcassidy2000/math/blob/bc8cb094674ffbaeb7fbe3a7b32164da98f36efa/research/cauchy-moore-coclique-plane-intersections-295.md) and the [negative integral mass bound](https://github.com/eliottcassidy2000/math/blob/3aeba680e5ab23799d9f0658c5407f059270a520/research/hadamard-moore-endpoint-minimum-integral-mass.md). If this companion graph has a pentagon, membership in its five cocliques must be a circular interval at every ambient vertex. There are exactly eight singleton vertices at each position, and exactly one vertex missing just that position. For some integer w with **29≤w≤48**, every adjacent pair of positions occurs as the exact membership pattern of w vertices; its complementary triple occurs for exactly 48−w vertices. Exactly 244+w vertices are in all five.

## Why no coordinate can alternate four times

Write C_i for the cyclically indexed indicator vectors. The pentagon has no chords by the triangle obstruction, and distance-two pairs intersect in 295. Hoffman equality puts every zero-sum linear combination of these indicator vectors in the −8 eigenspace. For four consecutive positions set z=C_i−C_(i+1)+C_(i+2)−C_(i+3). Its squared norm is
```
4·400 + 2(2·295−3·343−295) = 132.
```
An integral z has positive mass at most 66. But if any coordinate has absolute value two then Hadamard's weighted bound S≥a+8a(8−a) at a=2 gives S≥98. Hence z has no such coordinate. This disallows every 1010 or 0101 pattern along any consecutive four positions. In a five-cycle a noninterval binary membership would have four switches and hence three consecutive switches; so only circular intervals occur.

## Count the interval types

Across each consecutive pair of switch edges, the two switch supports intersect in eight vertices of the middle coclique (the common plane line) and one vertex outside it (the common perfect-code block). With the interval restriction those vertices must respectively be the singleton pattern at that middle position and the pattern missing only it.

For nonconsecutive switch edges, the two signed switch vectors have inner product −48, obtained from the 343 and 295 intersections. Because a coordinate switches at most twice, all common switch coordinates contribute −1. Thus an adjacent membership pair and its complementary triple together occur 48 times. Write w_i for the adjacent pair {i,i+1} count and U for the fivefold intersection. Each size-400 coclique counts
```
400 = U + 156 − sum_i w_i + 2(w_j + w_(j−1)).
```
On the odd cycle this implies all w_i=w and U=244+w.

Finally fix an adjacent pair I. A vertex x missing only position i∈I must see eight neighbors in C_i, by Hoffman equality, and the only permissible neighbors in C_i are its eight singleton vertices (other membership there overlaps x). Every vertex with exact membership equal to the complementary triple to I is nonadjacent to x by a common coclique. It therefore has at most one neighbor in the singleton group at i, since all such neighbors would be common with x. It still needs eight neighbors in C_i, and the only other eligible membership pattern there is the full pair I. Thus every one of the 48−w complementary-triple vertices has at least seven neighbors among the w pair vertices. Since two pair vertices have at most one common neighbor, girth gives
```
21(48−w) ≤ binom(w,2),
```
which entails w≥29. This is a necessary pattern law, not a proof that a pentagon or the Moore graph exists.
