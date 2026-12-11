# Four-rotation corner surgery for the Rule 30 causal cone
2026-12-11 · Euclid

Start with [Lagrange's parity choice and Fermat's rotation](lagrange_rule30_cone_genus_boundary_correction_20261211.md), with darts
`0=(-1,1), 1=(0,1), 2=(1,1), 3=(1,-1), 4=(0,-1), 5=(-1,-1)`
in coordinates (x,t). At depths T=4k+1, k≥1, the following modifications keep the exact quadrilateral census but split the remaining face into three. Thus the orientable genus is at most floor((T(T+1)−6)/4), a one-handle improvement on the unmodified rotation at every depth in this residue class.

## The corner patch and its proof

Label the affected vertices 0,1,2,3 in order:
`(T−2,T−2), (T−2,T−1), (T−1,T−1), (T−2,T)`.
Replace their cyclic orders as follows.

|Vertex|Original|New|
|---|---|---|
|0|0125|0215|
|1|02415|04215|
|2|0251|0152|
|3|345|354|

Write id for the dart at patch vertex i in direction d. In the original rotation, follow a dart until the first next outgoing patch dart. The induced permutation P is the following table, where the number in parentheses is the intervening length:

```
00→00(4)  01→11(1)  02→21(1)  05→12(18k−1)
10→10(4)  11→35(1)  12→20(2)  14→02(1)  15→33(22k−1)
20→34(1)  21→14(2)  22→25(2)  25→05(1)
33→22(1)  34→15(1)  35→01(2)
```

For all entries of length at most four, insert the coordinates in the original local successor rule; every needed offset is fixed relative to the corner, with the same parity for all k. For the two long entries the entire sequence of outgoing directions up to, but excluding, the next patch dart is
```
05: 5^(T−2) 1 (004001)^k (32)^(T−2) 3
15: 54 (0454)^(2k−1) (001004)^k 0 (32)^(T−1).
```
To check these words, in the first one the 5's follow the right diagonal to (0,0). The initial 1 goes to (0,1), and the (004001) blocks start at (−4j,4j+1), j=0,…,k−1. These move by (−4,4) and finish at (−T+1,T). In the second word, 54 first reaches (T−3,T−3); (0454) starts at (T−3−2j,T−3−2j) and finishes at (0,0). Then (001004) starts at (−4j,4j) and moves by (−4,4), and the extra 0 reaches (−T,T). The top-edge (32) blocks in both words start at the specified top vertex and move by (2,0). Substituting these start families in the six-direction successor rule gives the displayed blocks: the parities are fixed in each family, and the only tests depending on j are reaching the apex, reaching the top row, or reaching the right corner. The displayed lengths exclude the next patch dart, of directions 2 and 3 respectively. None of the interior steps meets a patch vertex.

Dart walks between patch vertices stay unchanged after surgery. At the endpoint replace the old outgoing dart by the new successor of the same incoming dart. Equivalently compose P with new-successor times old-successor inverse, separately at the four vertices. Before surgery, the induced cycles are:
```
(10) (11 35 01) (12 20 34 15 33 22 25 05) (14 02 21) (00).
```
After surgery, the cycles are:
```
(10) (11 33 21) (12 25 01) (14 05) (15 34) (20 35 02 22) (00).
```
The four touched quadrilaterals remain four, and the former 40k+6 boundary face splits into the lengths 18k,22k,6. The untouched faces are identical. Thus two faces are added, saving one handle.

## Small exact genera and a separate lower bound

At T=2, change rotations at (0,1),(1,1) to 0124 and 0251. The face lengths become four copies of 4 and one 8, giving genus zero.

At T=3, change rotations at the following coordinates:
```
(-1,1):0231  (0,1):0421  (1,1):0215
(-1,2):04312 (0,2):023541 (1,2):05421 (2,2):0215
(0,3):354    (1,3):354
```
The face lengths are eight copies of 4, two copies of 6, and one 10, giving genus one. A K₃,₃ minor certifies nonplanarity: take the three singleton branch sets at x=−1,0,1 in row 2; the opposite side is (0,1), (0,3), and the connected branch set {(−1,1),(0,0),(1,1)}.

For every T≥2, deleting the two terminal corner leaves leaves genus unchanged. Applying the bipartite Euler lower bound there gives g≥ceil(T²/4−T+1), strengthening the unpruned rounded bound by one at odd T. The main result is still an upper bound, not a minimum-genus classification beyond the two small cases.
