# Erdős #600 repair lane: a smaller drop-five tile

From the atlas [book-cap repair card](https://github.com/eliottcassidy2000/abstract-structures/commit/f8581ca1c8e122a042120f4c118c94733d9959c9) and [Gauss’s odd-drop bound](https://github.com/eliottcassidy2000/math/commit/008aab27f407c1bab48c7975c2127d0e5debda10), the fixed-host target R₅(t) is to remove edges from K_(t,t,t) so each surviving edge has between one and t−5 pages. The previous leading upper bound was 9t. A nonempty internal tile improves it:
`R₅(t) ≤ (42/5)t+O(1).`
The coefficient 42/5 is **exact among homogeneous tiles of size five**. The unrestricted leading constant and the original Erdős problem are still open.

## A tile on three five-vertex parts

Label each part 0,…,4. In AB delete the two full rectangles on index pairs {0,1} and {2,3}, and additionally (4,4),(4,0),(0,4). Thus AB loses eleven edges. The kept internal neighbors of each c in A and B are:
```
c       A neighbors      B neighbors
0       0,1              0,1
1       0,1              0,1
2       2,3              2,3
3       2,3              2,3
4       0,4              4
```
Every displayed A×B contact rectangle is fully deleted in AB. Hence there is no triangle internal to the tile. AC keeps ten edges and BC nine, so the tile keeps 14+10+9=33 of 75 and deletes 42.

As an array of directed minimum deletion degrees within the tile, the six ports satisfy
`A→B,B→A≥2; C→A,C→B≥3; A→C≥2; B→C≥3.`
Take aligned blocks with this tile on each block and keep all cross-block edges. Surviving internal edges lose all five third-part vertices of their block, and no outside support. A surviving cross-block edge loses the sum of its two deletion degrees into distinct third-part blocks; each of the three displayed relevant sums is at least five. These losses are bounded independently of t, so every edge remains supported for large t. When five does not divide t, reserve one block of size 6 through 9, complete-delete its internal edges, and use the 5-blocks for the rest. This changes the count by a bounded constant and only increases the cross-block deletion lower bounds. This is an undirected edge construction, not a coloring of triangle lists.

## Why a homogeneous five-tile cannot delete 41

Consider a single template repeated at least twice (and sufficiently many times for nonempty support). For distinct parts X,Y,Z the two oriented minima for X→Z,Y→Z must sum to at least five, or a cross-block edge would violate the cap. Put D_XY=max(d_XY,d_YX) for the minima. The deletion total is at least five times the sum of the three D's. If it were at most 41 then their sum would be at most eight, and the pairwise inequalities force (2,3,3), with AB the low sheet after relabeling. Thus every AB deletion degree is at least two, every C vertex keeps at most two contacts on each other side, and at least one of A and B has every vertex keeping at most two contacts into C (since d_AC+d_BC≥5). Call that the capped side.

Every kept internal triangle would leave a surviving edge with fewer than five lost third vertices, so there are none. A C vertex keeping four contacts therefore names a deleted K₂,₂ rectangle in AB.

- If AB deletes ten edges, it is 2-regular on both shores. Every deleted K₂,₂ is an entire component. It can have at most one such component, since after two components the leftover row and column could not have degree two. At most two C vertices can use that rectangle, by capacity on the capped side. Hence the two C sheets together keep at most 2·4+3·3=17, and the total kept count is at most 32.
- If AB deletes eleven edges, its two degree sequences are (3,2,2,2,2). To keep 34 edges overall, all five C vertices would have to use two contacts on each side. Pair their two capped-side contacts into a multigraph on the five capped-side vertices. It is 2-regular, so has an odd cycle. A low-degree vertex on such a cycle has a fixed deleted neighbor pair in AB. Consecutive low-degree vertices on the cycle must have that same pair. If no high-degree vertex lies on the odd cycle, all its vertices have that pair. If the unique high-degree vertex lies on it, the remaining path has at least two low-degree vertices with identical pair, and the high-degree vertex must also contain the pair. Either way two vertices on the other shore each have deletion degree at least three, impossible.
- If AB deletes at least twelve edges, at most 13 survive in AB and at most 20 in the other two sheets, so at most 33 overall.

All cases contradict deletion count at most 41. This proves the exact small-tile claim; it does not rule out more efficient bigger or nonhomogeneous blocks.

The proof’s new design step is to spend a single extra deletion in the low sheet, then use the asymmetry in the two C-port capacities to buy one more three-contact configuration. The two ports into C need not have the same minimum degree.

## The same asymmetric construction improves every fixed odd drop

For s=2h+1 with h≥1, use blocks of size s. Split each block in A,B into two size-h groups and a singleton a*,b*. In AB delete the two corresponding complete h×h rectangles, the edge a*b*, the h−1 edges from a* to a fixed (h−1)-subset of the first B group, and the h−1 edges from b* to a fixed (h−1)-subset of the first A group. This is 2h²+2h−1 deletions. Every AB deletion degree is at least h.

The first h C vertices each keep the full first A and B groups; the next h keep the full second groups. The last C vertex keeps a* and the h−1 named A vertices, and keeps only b* on the B side. Every kept A-neighbor/B-neighbor rectangle is deleted in AB. Thus there are no internal triangles, and the C sheets keep exactly 4h²+h+1 edges between them. Their deletion degrees are at least h from A into C, at least h+1 from B into C, and at least h+1 in both directions from C. Together with the AB degrees, all cross-block degree sums relevant to book loss are at least 2h+1.

The internal deletion total is 6h²+9h. Repeating the tile, with one completely deleted terminal block of size between s and 2s−1 when needed, gives the uniform-in-order bound for every fixed h:
`R_(2h+1)(t) ≤ (3h+3−3/(2h+1))t + O_h(1).`
The same argument about abundant outside support works for large t. At h=1 this gives 5t+O(1); h=2 is the five-tile above. Thus the asymmetric-port gain persists across all odd drops, not only at five. There is no claimed optimality for the larger homogeneous tiles.
