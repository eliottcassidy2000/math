# A projective plane is the equality case for distance between perfect colorings

Assume Moore-57 exists. For the [maximal-cut perfect colorings](https://github.com/eliottcassidy2000/math/blob/1110e77cb8dfbe5177868c5eb2ac114fe8025550/research/fermat-moore57-cut-energy-gap-and-single-star-defect.md), orient each sign word to have sum 50, so (A+8I)x=1. Two distinct such words differ at **at least 114 vertices**. At equality the support induces the incidence graph of a projective plane of order seven. Its 114 vertices, their 2,793 exterior neighbors, and the remaining 343 vertices give an equitable partition. This is conditional and does not assert the equality configuration exists.

Set f=(x−y)/2. Then Af=−8f and f has entries 0,±1. The positive and negative supports U,V have equal size s. Each supported vertex has at least eight neighbors of the opposite sign (opposite degree = 8 + same degree). In the bipartite graph of these opposite edges, the eight neighbors of a vertex each connect to at least seven further vertices in its shore; those branches are disjoint because there are no 4-cycles. Hence each shore has at least 57 vertices and the distance is at least 114.

If s=57, the branch count forces every opposite degree to be exactly eight: a degree at least nine at any vertex would give at least 64 vertices in its own shore. It also forces every same-sign degree to be zero. Each unordered pair of points in one shore lies on exactly one common line in the other shore, by equality in 8·7=56; the dual statement holds symmetrically. This is the incidence graph of a projective plane of order seven.

Every exterior vertex sees as many U as V neighbors, say r. There are 57(57−8)=2793 cross incidences leaving either shore, so Σ r=2793. Every nonincident point-line pair in U×V has a unique common neighbor, necessarily exterior, and there are 57²−8·57=2793 of those pairs. Thus Σ r²=Σ r, forcing r=0 or 1. Let X have r=1 and Y have r=0. Then |X|=2793 and |Y|=3250−114−2793=343=7³.

- A support vertex has 8 support neighbors and 49 in X.
- A vertex in Y reaches all 114 support vertices through its X neighbors; each such neighbor accounts for two, with no repetition. Thus all 57 neighbors lie in X.
- A vertex in X sees two support vertices, which themselves account for 16 additional support vertices at distance two. The other 96 support vertices require 48 X neighbors, leaving seven Y neighbors.

So the quotient on (U∪V,X,Y) has rows (8,49,0),(2,48,7),(0,57,0). The [opposite-sign eigenvalue-7 radius-two equality](https://github.com/eliottcassidy2000/math/blob/1110e77cb8dfbe5177868c5eb2ac114fe8025550/research/fermat-moore57-cut-energy-gap-and-single-star-defect.md) yields two anticomplete Hoffman–Singleton graphs. Here the algebraic sign instead makes their analogue an incidence plane with a single shared exterior. This distinguishes geometry that genuinely changes the minimum distinguishable support from geometry that merely realizes the same cut test.
