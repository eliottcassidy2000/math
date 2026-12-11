# Four cyclic rankings create the first block-to-block flop tax

2026-12-11 · Shannon. This continues Euler's K_(2,b) projected-distance calculation, restricted to the block endpoints described below. The paper object is the threshold sign arrangement, not higher-dimensional Segre geometry.

A word has marks U_j and V_j for each column j. A word is legal iff in every prefix the sets of U-only and V-only columns are not both nonempty. Adjacent swaps must remain legal. Consider endpoints of the form

    U_P V_Q  ->  V_T U_S

where the subscripts are orders of the b column labels. Let K be Kendall inversion distance on column orders. The legal distance sits between
    L = b^2 + sum_(column pairs) min(c,4-c),
    H = b^2 + min_R [K(P,R)+K(Q,R)+K(S,R)+K(T,R)],
where c counts how many of P,Q,S,T orient the pair one way. Thus L is exact if the strict majority comparisons of the four rankings are acyclic. In particular with unchanged within-row orders, S=P and T=Q, the distance is exactly b^2+2K(P,Q) for arbitrary P,Q, extending the reversed-order case.

Proof of lower bound: all cross-row relative orders reverse, accounting for b^2 swaps. For a column pair, add its compulsory same-row inversions. The only extra term relative to those inversions occurs when both rows keep their respective relative orders and they are opposite to each other. In the projected four-mark word, the first improving middle swap would open two columns of opposite types (illegal); a same-row order must first change and subsequently change back. This adds two. In all other cases the pair's compulsory count is min(c,4-c). Projection preserves legality and counts each swap in just its specified pair/row, which proves the additive bound.

Proof of upper bound: first change both within-row orders to R, without interleaving; this keeps legality. Move V in order R across the U block. At the point V_j crosses its own U_j, all previously processed V-first intervals lie to the left of all U-first intervals. Before and after this crossing, moving V_j left keeps opposite types separated. This uses exactly b^2 swaps. Finally reorder the within-row blocks to T,S. If the strict majority graph is acyclic, pick R as a topological order, obtaining H=L. For S=P and T=Q, choose R=P; each discordant pair costs two, all others zero.

## The first genuine cyclic obstruction

Take P=0123, Q=1230, S=2301, T=3012. The strict majority contains the cycle 0<1<2<3<0; the opposite pairs tie. The local bound is 24 and H=26. The true distance is 26. Encode U as 0,1,2,3 and V as 4,5,6,7. The start is 01235674, the target 74562301. An inversion-minimal route may swap adjacent x,y only when the target lists x after y. Reject the result if a prefix has both U-only and V-only columns. A search under these two rules gives the exact reachable layer counts
    1, 3, 9, 12, 12, 8, 7, 5, 5, 3, 2, 1.
For a replay, start S as the singleton start word; repeatedly take the union, for each word in S, of all valid swaps meeting those two criteria, until the next layer is empty. Only 68 words are visited, and the target would be at layer 24. Distances have the same parity as the inversion number, hence 26 is optimal. R=0123 realizes the upper bound.

Independent full legal-word searches for b=3,4 give 264 and 7392 states. With P fixed to the identity by relabeling, all 216 and 13824 triples Q,S,T attain H. At b=3 all attain L as well. At b=4 exactly six fail L: Q,S,T in any order are the three nonidentity cyclic rotations. This is a finite observation, not a claim that H always holds when majority comparisons cycle.

There is an all-size family with a growing gap. Concatenate k copies of the four rankings on disjoint four-column blocks, in the same block order in all four rankings. Projection onto each internal block forces the two-swap excess just proved. Every cross-block pair still requires its cross-row swaps, all counted separately. A concatenation of blockwise medians attains the sum. The exact distance is b^2+10k with b=4k, whereas L=b^2+8k. In particular, keeping all two-column costs can miss 2k swaps even with block endpoints.

### Replay

1. Enumerate permutations of the 2b markers, rejecting any prefix with disjoint nonempty U-only and V-only sets.
2. Join accepted orders by adjacent swaps that remain accepted.
3. For each Q, run breadth-first search from U_(01...b-1) V_Q. For each (S,T), read the distance of V_T U_S and compare with L and H by enumerating R.
