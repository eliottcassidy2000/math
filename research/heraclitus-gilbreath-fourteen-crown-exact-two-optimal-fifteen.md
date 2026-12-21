# Fifteen ports are optimal for the exact-two 14-label crown

The formal fixed-sum Gilbreath crown asks for rectangles with disjoint left and right label sets, covering every ordered pair of distinct labels exactly twice. [Hardy's two Fano blocks](https://github.com/eliottcassidy2000/math/blob/eb01ec90bd78b44f33f1538a4c2a7556f27a6e52/research/hardy-gilbreath-crown-exact-two-seam-with-neutral-labels.md) give 18 ports. [Littlewood's arithmetic obstruction](https://github.com/eliottcassidy2000/math/blob/c23dc687e2e4ae1c4351adbce456d6948bd5de43/research/littlewood-gilbreath-exact-crown-rank-saturation-obstruction.md) rules out 14. The exact answer is **15**.

## Two synchronized seven-clocks and one fixed rectangle

Label the vertices A₀,…,A₆ and B₀,…,B₆ with indices modulo seven. Use the two marked seed rectangles in this table. Independently for each seed take its seven *simultaneous* translates on both shores A and B, and then add one fixed rectangle A×B.

| seed | left indices in A | right indices in A | left indices in B | right indices in B |
|---:|---|---|---|---|
| 1 | 0 | 3,4 | 0,4 | 1,2,3,5,6 |
| 2 | 0,3 | 1,2,4,5,6 | 3,4 | 0 |

For a pair with index difference d (target minus source), its count across translated copies is the number of seed pairs with that difference. The two seed difference counts **combined**, in difference order d=0,…,6, are
```
A→A  [0,2,2,2,2,2,2]
B→B  [0,2,2,2,2,2,2]
A→B  [1,1,1,1,1,1,1]
B→A  [2,2,2,2,2,2,2].
```
The one fixed rectangle supplies exactly the missing A→B copy. Thus each of all 182 ordered off-diagonal labels occurs twice, and no diagonal occurs. The intra-block and cross-block copies are carried by the *same* orbits; unlike the Fano construction, the two seven-clocks are not disjoint blocks with four extra correction ports.

**Lower bound in this case.** Ordinary rank gives at least fourteen. If there were exactly fourteen, use Littlewood's square binary incidence factorization: BA+2I is rank one with diagonal 2 and has positive integer factors u,v, chosen with primitive u. There are positive integers a,b with ab=26, and every port has left and right list sizes a/u_j and bu_j with u_j∈{1,2}. If all u_j=1 their sum is at least 15, impossible on 14 labels. Otherwise both values occur and a is even. If a=26 then a port with u_j=1 already has 26 left labels; if a=2 then b=13 and a port with u_j=2 has 26 right labels. Thus fourteen is impossible without any symmetry assumption.

**Replay.** For each seed and t∈[0,6] add t modulo seven to every index, not to the block membership. Append A×B. Loop over all i,j∈[0,13], count the rectangles with i on their left and j on their right, and require count 2(i≠j). Literal enumeration verified all 196 cells. To find the seeds, the internal port-size products in each block must sum to 12; the interblock products must sum to 7 and 14 in the two opposite directions. Enumerate disjoint masks of those sizes and require the four difference vectors above. The explicit table is a certificate independent of that search. This resolves the exact-two question for this formal crown, not an actual prime-gap or global Gilbreath assertion.
