# Actual prime theta board: exact modular repair frontier and nonlinear read budget

2026-12-21 Shannon. Independently reproduced both missing-tape prime roots in [Neményi's actual mixed-phase theta board](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md). The new target is modular additive placement rather than mere prime occurrence.

## New actual roots and sharp phase repair budget

Keep the board in order
```
3263453436  3263615436  3263435436
5423453436  5423615436  5423435436
```
The six initial actual root phases modulo 2310 are (1591,691,271 ; 271,271,271). The differences between rows are 1320,420,0. Any additive phase chart needs all three differences equal; one changed entry affects just one difference, hence two changes were necessary.

Enumerating each tape's admissible phases (exact retained-site divisibility by 2,3,5,7,11), there are 104 additive phase charts in total. Exactly six require only two changed initial entries, so the lower bound is sharp. The six are
```
271  271  271 | 271  271  271
271  691  271 | 271  691  271
1591 271  271 | 1591 271  271
1591 691  271 | 271  1681 1261
1591 691  271 | 1591 691  271
1591 691 1591 | 271 1681 271
```

Targeted scans through 1.5 trillion give **two new consecutive occurrences** of bottom-middle tape 5423615436:
* 1,028,587,789,381, phase 691;
* 1,026,254,085,151, phase 1681.
Each has exact offsets (0,10,18,22,28,40,42,52,60,66,78), tested by trial division of every candidate offset. So the minimum missing actual occurrence count falls to **one** relative to the known phase library. The four remaining one-hit options are:

[[271,691,271,271,691,271],[1591,691,271,271,1681,1261],[1591,691,271,1591,691,271],[1591,691,1591,271,1681,271]]

In words, find any one of:
* 3263453436 in phase271;
* 5423435436 in phase1261;
* 5423453436 in phase1591;
* 3263435436 in phase1591.

The last three variants were scanned through 1.5 trillion without a consecutive hit; a near match of bottom-left at 1,030,026,060,961 has extra prime +6. The first variant has been scanned in the original phase to 5.775 trillion. Finding a new phase-compatible occurrence would verify modular additivity of the six roots, **not** actual integer additive placement (which requires equality of the root differences, rather than congruence).

Admissible phase lists, initial/updated charts and scan data:

{"P":[[271,541,961,1531,1591,1951],[271,481,691],[271,691,961,1591,1951,2011],[211,271,541,1261,1531,1591],[271,481,691,1261,1471,1681],[271,691,1261,1591,1681,2011]],"have":[[1591],[691],[271],[271],[271,691,1681],[271]],"cost":1,"wins":[[271,691,271,271,691,271],[1591,691,271,271,1681,1261],[1591,691,271,1591,691,271],[1591,691,1591,271,1681,271]],"count":{"1":4,"2":6,"3":22,"4":28,"5":26,"6":18}}

[{"w":"5423453436","B":1591,"hi":649350649,"cand":140853,"endpoint":17679,"all":[{"r":1030026060961,"a":[0,6,10,18,22,28,36,46,52,60,66,78]}],"hit":[]},{"w":"5423615436","B":691,"hi":649350650,"cand":98299,"endpoint":13156,"all":[{"r":1028587789381,"a":[0,10,18,22,28,40,42,52,60,66,78]}],"hit":[1028587789381]},{"w":"5423615436","B":1681,"hi":649350649,"cand":98005,"endpoint":12764,"all":[{"r":1718717911,"a":[0,10,18,22,28,36,40,42,52,60,66,70,72,78]},{"r":116698760011,"a":[0,10,18,22,28,40,42,52,60,66,70,72,78]},{"r":622466535601,"a":[0,10,16,18,22,28,40,42,52,60,66,78]},{"r":897611240821,"a":[0,10,18,22,28,36,40,42,52,60,66,78]},{"r":1026254085151,"a":[0,10,18,22,28,40,42,52,60,66,78]}],"hit":[1026254085151]},{"w":"5423435436","B":1261,"hi":649350649,"cand":129921,"endpoint":16472,"all":[],"hit":[]},{"w":"3263435436","B":1591,"hi":649350649,"cand":123690,"endpoint":15602,"all":[],"hit":[]}]

The separate targeted all-phase survey for the first two missing tapes reproduced the two key actual roots. It searched until the first hit in each phase or the 1.5 trillion cutoff:

[{"w":"3263453436","B":541,"hi":649350650,"cand":133310,"endpoint":17053,"all":[{"r":194869925791,"a":[0,6,10,22,28,36,46,52,60,66,76,78]},{"r":559873254481,"a":[0,6,10,22,28,36,46,52,60,66,76,78]}],"hit":[]},{"w":"3263453436","B":961,"hi":649350649,"cand":133086,"endpoint":16928,"all":[{"r":330198310171,"a":[0,6,10,22,28,30,36,46,52,60,66,78]},{"r":383081241811,"a":[0,6,10,22,28,36,46,52,58,60,66,78]},{"r":1174059231151,"a":[0,6,10,22,28,36,46,48,52,58,60,66,78]}],"hit":[]},{"w":"3263453436","B":1531,"hi":649350649,"cand":133585,"endpoint":17166,"all":[],"hit":[]},{"w":"3263453436","B":1591,"hi":649350649,"cand":106903,"endpoint":13819,"all":[{"r":879166507501,"a":[0,6,10,22,28,36,46,52,58,60,66,76,78]},{"r":1030026060961,"a":[0,6,10,18,22,28,36,46,52,60,66,78]},{"r":1205491353271,"a":[0,6,10,22,28,36,46,52,60,66,78]}],"hit":[1205491353271]},{"w":"3263453436","B":1951,"hi":649350649,"cand":132478,"endpoint":16895,"all":[{"r":40253204941,"a":[0,6,10,22,28,36,46,52,60,66,70,78]}],"hit":[]},{"w":"3263615436","B":481,"hi":649350650,"cand":155479,"endpoint":19831,"all":[{"r":596589260671,"a":[0,6,10,22,28,40,42,48,52,60,66,78]},{"r":808364669131,"a":[0,6,10,12,22,28,40,42,52,60,66,78]}],"hit":[]},{"w":"3263615436","B":691,"hi":649350650,"cand":26780,"endpoint":3941,"all":[{"r":257042109091,"a":[0,6,10,22,28,40,42,52,60,66,78]}],"hit":[257042109091]}]

The root scans employ exact modular rejection filters through 199, trial factors through1011 and strong base-2 composite rejection; complete interval trial division certifies hits. The only small-number exception to rejecting divisibility is equality with the test prime; direct trial division below 1012 finds no whole template witness. No gaps in the listed positive certificates depend on this exception.

## Repetition theorem now has an actual prime block bank

The theta board is two disjoint perfect matchings between the three suffix labels and mod-three labels, with the two prefixes as the thin shore. After swapping the names of the shores it is exactly the single-cycle n=3 case of the [nonlinear marginal aggregate theorem](shannon-gilbreath-repeated-hexagon-aggregate-nonlinear-marginal-smith.md). Therefore selecting independently among these six **verified prime blocks**, aggregating K choices, yields precisely binom(K+5,5) distinct inventories, exact column rank 7K−1 and torsion Z/3. Keeping block identities yields (Z/3)^K. This is now unconditional for a bank of independently selected actual blocks; the concatenation into a single consecutive-prime tape or an additive root layout remains separate.

## Exact fault budget on the verified theta bank

For independently read physical occupancy, prime offset at an indexed prime, and actual half-gap, ignore constant queries and normalize outcome labels. There are exactly four nonconstant partitions, in the six-word order above:
```
A=000111; B=010010; C=011011; D=012012.
```
The capacity of independent reports of these types is (7,4,4,1) across the three modalities. A reads prefix, D reads the full suffix. Only B,C are available from the individual binary suffix cuts. Fixed no-fault budget is two (A,D), whereas physical/offset reads alone require three. For physical reports, the eight possible optimal fixed banks pick one each of offsets {6,18}, {36,40}, {42,46}. For indexed primes the optimum banks use positions (1,5,6) or (2,5,6), numbering from the root at zero.

For fixed required pair separation d, three critical pairs force respectively a>=d, b+q>=d, c+q>=d where (a,b,c,q) are chosen report counts and q<=1 from D. These are sufficient for every different label pair (and for full word recovery); all three critical pairs have different labels. Hence the sharp fixed size is 3d−1 for d=1..5, impossible beyond. In particular one independent false report needs 8 fixed, two need 14 fixed. For one/two flagged erasures it needs 5/8 fixed.

The exact adaptive sizes, allowing all three modalities and distinct reports, are 2 no-fault, 6 one-lie, 10 two-lie, and 4/5 for one/two erasures. For these small budgets the proof is an exhaustive finite recurrence: store the remaining lie allotment s_i for each possible state i, −1 for excluded; and the four remaining physical capacities. For query j and answer b reduce s_i by one on a mismatch (or discard on a non-erased mismatch for erasures), decrement capacity j, take the worst allowed response branch and minimize over available query types. Include an all-wrong answer branch when possible. Stop with zero queries exactly when all surviving states have the same target label. This gives the same optimum for label-only and full-word identification. The output of the exact recurrence is below; 99 means impossible. One indexed/physical-only lie is 9 fixed/7 adaptive, so the direct arithmetic half-gap saves one further query in each model.

[{"f":[0,0,0,1,1,1],"reads":[{"kind":"occupancy","i":3},{"kind":"occupancy","i":9},{"kind":"indexed","i":1},{"kind":"indexed","i":2},{"kind":"gap","i":1},{"kind":"gap","i":2},{"kind":"gap","i":3}]},{"f":[0,1,0,0,1,0],"reads":[{"kind":"occupancy","i":18},{"kind":"occupancy","i":20},{"kind":"indexed","i":5},{"kind":"gap","i":5}]},{"f":[0,1,1,0,1,1],"reads":[{"kind":"occupancy","i":21},{"kind":"occupancy","i":23},{"kind":"indexed","i":6},{"kind":"gap","i":7}]},{"f":[0,1,2,0,1,2],"reads":[{"kind":"gap","i":6}]}]
[{"name":"gap","e":0,"fixedLie":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveLie":[2,2],"fixedErasure":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveErasure":[2,2]},{"name":"gap","e":1,"fixedLie":[{"best":99,"opts":[]},{"best":99,"opts":[]}],"adaptiveLie":[99,99],"fixedErasure":[{"best":5,"opts":[[2,1,1,1]]},{"best":5,"opts":[[2,1,1,1]]}],"adaptiveErasure":[4,4]},{"name":"gap","e":2,"fixedLie":[{"best":99,"opts":[]},{"best":99,"opts":[]}],"adaptiveLie":[99,99],"fixedErasure":[{"best":99,"opts":[]},{"best":99,"opts":[]}],"adaptiveErasure":[99,99]},{"name":"all","e":0,"fixedLie":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveLie":[2,2],"fixedErasure":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveErasure":[2,2]},{"name":"all","e":1,"fixedLie":[{"best":8,"opts":[[3,2,2,1]]},{"best":8,"opts":[[3,2,2,1]]}],"adaptiveLie":[6,6],"fixedErasure":[{"best":5,"opts":[[2,1,1,1]]},{"best":5,"opts":[[2,1,1,1]]}],"adaptiveErasure":[4,4]},{"name":"all","e":2,"fixedLie":[{"best":14,"opts":[[5,4,4,1]]},{"best":14,"opts":[[5,4,4,1]]}],"adaptiveLie":[10,10],"fixedErasure":[{"best":8,"opts":[[3,2,2,1]]},{"best":8,"opts":[[3,2,2,1]]}],"adaptiveErasure":[5,5]},{"name":"occidx","e":0,"fixedLie":[{"best":3,"opts":[[1,1,1,0]]},{"best":3,"opts":[[1,1,1,0]]}],"adaptiveLie":[3,3],"fixedErasure":[{"best":3,"opts":[[1,1,1,0]]},{"best":3,"opts":[[1,1,1,0]]}],"adaptiveErasure":[3,3]},{"name":"occidx","e":1,"fixedLie":[{"best":9,"opts":[[3,3,3,0]]},{"best":9,"opts":[[3,3,3,0]]}],"adaptiveLie":[7,7],"fixedErasure":[{"best":6,"opts":[[2,2,2,0]]},{"best":6,"opts":[[2,2,2,0]]}],"adaptiveErasure":[4,4]},{"name":"occidx","e":2,"fixedLie":[{"best":99,"opts":[]},{"best":99,"opts":[]}],"adaptiveLie":[99,99],"fixedErasure":[{"best":9,"opts":[[3,3,3,0]]},{"best":9,"opts":[[3,3,3,0]]}],"adaptiveErasure":[5,5]},{"name":"occgap","e":0,"fixedLie":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveLie":[2,2],"fixedErasure":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveErasure":[2,2]},{"name":"occgap","e":1,"fixedLie":[{"best":8,"opts":[[3,2,2,1]]},{"best":8,"opts":[[3,2,2,1]]}],"adaptiveLie":[6,6],"fixedErasure":[{"best":5,"opts":[[2,1,1,1]]},{"best":5,"opts":[[2,1,1,1]]}],"adaptiveErasure":[4,4]},{"name":"occgap","e":2,"fixedLie":[{"best":99,"opts":[]},{"best":99,"opts":[]}],"adaptiveLie":[99,99],"fixedErasure":[{"best":8,"opts":[[3,2,2,1]]},{"best":8,"opts":[[3,2,2,1]]}],"adaptiveErasure":[5,5]},{"name":"idxgap","e":0,"fixedLie":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveLie":[2,2],"fixedErasure":[{"best":2,"opts":[[1,0,0,1]]},{"best":2,"opts":[[1,0,0,1]]}],"adaptiveErasure":[2,2]},{"name":"idxgap","e":1,"fixedLie":[{"best":8,"opts":[[3,2,2,1]]},{"best":8,"opts":[[3,2,2,1]]}],"adaptiveLie":[6,6],"fixedErasure":[{"best":5,"opts":[[2,1,1,1]]},{"best":5,"opts":[[2,1,1,1]]}],"adaptiveErasure":[4,4]},{"name":"idxgap","e":2,"fixedLie":[{"best":99,"opts":[]},{"best":99,"opts":[]}],"adaptiveLie":[99,99],"fixedErasure":[{"best":8,"opts":[[3,2,2,1]]},{"best":8,"opts":[[3,2,2,1]]}],"adaptiveErasure":[5,5]}]

This distinguishes independently faulty reports from shared underlying prime-site corruption (which is not assumed). The occurrence proof is unconditional; the read budget refers to this explicitly named six-block bank, not the unknown full set of all prime tapes.

Archive connections: [Mac Lane style overlap guard certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/4690dd41c3d89d6b52fef56f5bc3bed564768cf0/concepts/marked-path-jet-comparison/gilbreath-crown-unique-local-phase-obstruction.md) for comparing the row differences, [Prouhet robust ideal recovery](prouhet-robust-ideal-recovery-before-radix.md) for independent read failures versus shared errors, and [three-shore fixed-label torsion](https://github.com/eliottcassidy2000/abstract-structures/blob/fd78d49d270b95dabb89893450b7f951b2e1479e/abstract-concepts/linear-three-shore-fixed-label-torsion-growth.md) for changing the distinguished shore without changing the hypergraph.
