# The five-symbol rainbow-menu obstruction needs exactly ten coordinates

There are nine named menus, and each coordinate partitions them into five digit classes. Every five-set must be rainbow somewhere. The [ten-coordinate construction and earlier nine lower bound](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md) are sharp at **ten**: nine coordinates cannot cover all 126 five-sets, even with unbalanced coordinates. This completes the quinary menu question (not prime-phase realization).

## Balanced cuts and overlap budget

A balanced coordinate, with class sizes (2,2,2,2,1), covers 16 five-sets. With an auxiliary vertex paired to the singleton it is a perfect matching on ten vertices; the 126 five-sets are the unordered balanced cuts, represented by the shore not containing the auxiliary vertex. A cut is covered iff it crosses every edge of the matching. Every pair of balanced coordinates has a common cut, by alternating 2-coloring of the cycles of their union. A nonbalanced coordinate covers at most 12 five-sets: the next product of five positive integer parts of 9 is 3*2*2*1*1. This upper bound also covers coordinates lacking a digit.

Assume a cover by nine coordinates. Let b be the balanced count, t the maximum number of balanced matchings covering a common cut. The capacity bound gives b≥5. The repeated-coverage excess (total incidences minus 126) is at most E=4b−18. For the balanced matchings alone, the sum over repeated cuts of (size of their matching set minus 1) is at most E. These matching sets cover all edges of K_b as cliques. A group of size z spends z−1 excess and provides binom(z,2) edge incidences. Consequently binom(b,2)≤(t/2)E.

* b=5 is impossible (E=2 and t≤5).
* b=6 requires t=6: if t≤5, equality in 15≤(5/2)6 would require every repeated group to have size 5, but spends 4 each and cannot spend exactly 6.
* b=7 requires t≥6. If t≤4, at most 20 edge incidences are available. With t≤5 and at least one size-five group, the only repeated-group size lists with at most 10 excess and at least 21 incidences are (5,5,2), (5,5,3), (5,5,2,2), and (5,4,4). This list follows from partitions of the excess into parts 1 through 4. Two size-five groups in K7 repeat at least 3 edges, so the first three lists cover at most 20 distinct edges. For (5,4,4), each size-four group shares an edge with the size-five group, so at least two edge incidences are redundant, even if it is the same edge repeated twice. Again at most 20 distinct edges.
* b=8 requires t≥5: equality at t=4 would require spending all 14 excess in groups spending 3 each.
* b=9 requires t≥5: equality at t=4 would partition the edges of K9 into K4s. At each vertex this would partition eight incident edges into groups of three, impossible.

## Separate the 100 distance-two cuts

Choose a cut S with t crossing matchings, splitting the ten vertices into A and B of size five. Relative to S any unordered balanced cut is uniquely represented by exchanging k vertices in A with k in B, for k=0,1,2 (complementing gives distances 5,4,3). There are 1,25,100 such cuts, respectively.

For a matching let i be its number of edges internal to A (also the number internal to B). The count of distance-two cuts fully crossing it is
```
2^(2i) binom(5−2i,2−i) = 10,12,16 for i=0,1,2.
```
Choose one endpoint of each of the 2i internal edges to exchange, then exchange both ends of 2−i of the cross edges. Call a matching with i=2 a saturated matching. All its cuts have distance two. Each saturated matching meets each of the t base-cut matchings in at least one distance-two cut.

Here is the quantitative form of that overlap. At a distance-two cut let a and g denote the multiplicities among the t base-cut matchings and the chosen saturated matchings, respectively. If both are positive, the cut contributes ag incidences to these pairs and spends at least a+g−1 excess in the distance-two shell. The sum of ag is at least t times the number of saturated matchings. Also a+g≤t, since t is the maximum balanced multiplicity over *all* cuts. For t=5 we have ag/(a+g−1)≤3/2, with equality only for (a,g)=(2,3) or (3,2), each costing four. For t=6 the ratio is at most 9/5. Using only one saturated matching, its overlap with t base-cut matchings alone spends at least t excess, since then ag=a=a+g−1.

### Rule out t≥6

For b=6,t=6 the shell capacity is at most 60+3·12=96. For b=7,t=7 it is at most 70+2·12=94. With b=7,t=6 its maximum is 60+16+2·12=100, but equality requires a saturated matching, which forces six repeated incidences. For b=8,t≥7 the capacity is at most 70+16+12=98. With b=8,t=6, capacity is below 100 unless one of the two remaining balanced matchings is saturated; the maximum 60+32+12=104 then cannot pay the six required excess.

With b=9, t≥8 gives at most 80+16=96. If t=7 both remaining matchings must be saturated just to reach 100, but the maximum 70+32=102 cannot pay the seven repeated incidences. If t=6, with at most two saturated matchings and at least one, the maximum 60+16+16+12=104 cannot pay six (with none it is below 100). With all three saturated, capacity 108 leaves eight excess. The 18 pair incidences with the base-cut matchings require at least 18/(9/5)=10 excess. Thus t=5 is the only remaining possibility, with b∈{8,9}.

### Finish the t=5 case

Let g be the number of saturated matchings. The capacity of the distance-two shell is at most 50+4·12+4g=98+4g. With g=0 it fails to reach 100. For g=1,2,3 the available excess is respectively 2,6,10, but the 5g cross incidences require at least (10/3)g excess. The only non-strict comparison is g=3, where equality requires every used repeated cut to spend exactly four excess, incompatible with spending exactly ten. Thus g=4, so all nine coordinates are balanced: five cross S and four are saturated.

The 25 distance-one cuts must now be covered by the five matchings crossing S. Each covers five, one for each of its A–B edges. Hence the five matchings decompose K_{5,5} into five perfect matchings.

Tabulate the distance-two cuts in a 10×10 array: the row chooses the two exchanged vertices from A, and the column chooses the two from B. In each row the five base-cut matchings cover at most five columns. A saturated matching covers a product of four rows and four columns: on A its two exchanged vertices must select one endpoint from each internal edge, and similarly on B. Every row therefore needs at least **two** saturated matchings to supply its at least five remaining columns. This requires at least 20 row incidences, but the four saturated matchings supply exactly 16. Contradiction.

The ten-coordinate witness from the cited source supplies the upper bound. The lower bound uses no search and allows every digit-class partition.
