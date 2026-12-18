# The 31-label progression conflict graph packs exactly 50 in each clock

In [Euler's three Cayley conflict graphs](./tournament-31-progression-conflict-cayley-three-blocks.md), the independence number of each 155-vertex component is **50**. Thus the largest pair-disjoint set of progression triangles on 31 vertices has size **150**. There is a doubling-equivariant extremizer in each component whose five uncovered pairs are exactly a pentagon. Combining the three extremizers leaves three disjoint pentagons and therefore cannot be extended by even one triangle.

## Why 51 is impossible before checking positions

Within one clock write d_i=2^i d_0, i mod 5 (with d_5=d_0 mod 31), and k_i for the number of selected progressions of step d_i. Each contributes two edges of distance d_i and one of distance d_(i+1). Pair disjointness gives

    2k_i+k_(i−1)+e_i=31,    e_i≥0

where e_i is the number of uncovered edges of distance d_i. At most floor(155/3)=51 progressions fit. If 51 fit, Σe_i=2. Over Z/33 take the cyclic weights w=(1,−2,4,−8,16); then 2w_i+w_(i+1)=0, including the wrap because 32+1=33. Consequently Σw_i e_i≡31·Σw_i≡11 mod 33. But no sum of two entries of w, even with repetition, equals 11 mod 33. As the deficits total two this is impossible. This extra bound is arithmetic; the fractional edge budget alone misses it.

## A short equivariant witness

For the clock of step 1 and every i=0,…,4 use the ten midpoint positions d_i x mod 31 with

    x ∈ {0,2,4,6,8,10,12,14,24,26}.

For step d_i write its physical distance-edge pair as {d_i y,d_i(y+1)}, y mod 31. In those coordinates the two short edges from same-step progressions have starts S−1 and S; the long edges from previous-step progressions have starts (S−1)/2 (division mod 31). Direct comparison of these three ten-element sets gives a disjoint union equal to all residues except −2:

    S−1:       1,3,5,7,9,11,13,23,25,30
    S:         0,2,4,6,8,10,12,14,24,26
    (S−1)/2:  15,16,17,18,19,20,21,22,27,28

Thus 150 pairs are covered exactly once by the 50 progressions. The uncovered edges are {−2d_i,−d_i}, one per distance. They form the single five-cycle on the orbit of −d_0 under doubling. Multiply the witness by 3 and 5 for the other two clocks. Their vertex cycles lie in distinct multiplicative cosets and are disjoint. Distances of the three clocks do not overlap, so all 150 triangles coexist. The remaining pair graph is triangle-free and no additional triangle can use only uncovered pairs.

This is a partial Steiner packing using only progressions: it supplies pair-conflict capacity and a pentagon boundary, not a noncyclic completion of the named legal reserve.
