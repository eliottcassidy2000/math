# A 149-progression sheet fits beside 22 cyclic sheets

The [named 23-sheet reserve excludes 149](./tournament-31-named-reserve-two-saturated-clocks-impossible.md). On a **different physical placement**, a one-block progression loss is possible: there is a 31-site Steiner sheet with **149 arithmetic-progression triangles** disjoint from **22 full cyclic Steiner sheets**. For this specific 149-progression sheet, 22 is the maximum number of disjoint cyclic sheets on the same chart. This neither completes the original named reserve nor proves that all 149-progression sheets have that ceiling.

Start with the [unique mixed fill of three rainbow leaves](./tournament-31-three-mersenne-leaves-exact-steiner-completion.md) for

    (0,1,3,7,15), (0,3,15,21,7), (16,21,0,18,7).

Recover the progression triangles from the unique layer inverse and fill the three leaves with their five legal triangles. Make the four-for-four trade

    remove (0,1,3), (0,18,7), (15,1,18), (15,3,7)
    add    (0,1,18), (0,3,7), (15,1,3), (15,18,7).

The pair set is unchanged, and the progression count falls by one. The six legal triangles are (0,15,21), (7,16,21), (0,1,18), (0,3,7), (1,3,15), (7,15,18). The [standalone replay](tournament-31-22-cyclic-sheets-plus-a-149-progression-steiner-sheet-replay.js) reconstructs the sheet, develops 22 lists of cyclic starters, checks separately that each sheet covers every pair exactly once, and checks all 3,565 physical triangles are distinct.

For the matching fixed-sheet upper bound, these six legal triangles block one translation orbit each, from six different signatures. In the [integer maximum-packing replay](./tournament-31-cyclic-steiner-maximum-23-replay.cpp), their zero-based IDs are 11,22,25,29,47,54. Keep the live mask u and remove those six bits from the doubled mask. Searching for 23 additional sheets then fails in 21,667 nodes. This test suffices because every legal signature has exactly two orbit copies and arithmetic progressions never occur in a full cyclic sheet on 31 labels. The proof uses actual disjointness, not an orbit inventory as a substitute for placement.
