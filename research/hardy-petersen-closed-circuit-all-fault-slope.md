# Petersen closed circuits: sharp cost at every distance divisible by eight

Extend the [fixed closed-circuit audit through distance four](https://github.com/eliottcassidy2000/abstract-structures/blob/b4f2460d711528b9e9f993d4356d0057e1544397/research/petersen-closed-circuit-optimal-fault-and-traversal.md). The trusted pentagons leave the color marks x_1,...,x_5 with sum zero, and we ask only for what closed circuits see. Allowed informative reports are pair sums (hexagons, or longer nonagons up to sign) and single marks (octagons). Repeats are separate observations.

For target distance d, every universal bank requires at least ceil(15d/8) reports and at least ceil(25d/2) total edge traversals. Both are attained when d is divisible by eight. In general both optima differ from these linear values by at most an absolute constant.

## Lower bounds: two small binary difference orbits

Let H count pair reports, O single reports. Use the same binary subgroup of mod-four flags as the earlier note; the five color marks are an even subset of order-two elements. There are ten weight-two words and five weight-four words.

- A pair report detects six weight-two words and two weight-four words.
- A singleton detects four weight-two words and four weight-four words.

Every nonzero word must be detected d times, so 3H+2O>=5d and 2H+4O>=5d. Taking one quarter of the first plus one eighth of the second gives H+O>=15d/8. Taking one of the first plus three halves of the second gives 6H+8O>=25d/2, the latter a lower bound on traversal cost even with nonagons. This only needs mod-four physical differences.

## One distance-eight block works over every group

Take each of the ten omitted pairs once, using hexagons, and each of the five omitted colors once, using octagons. It costs 15 reports and 100 traversals. Let s count nonzero marks in a nonzero residual word.

- s=2: six cross-pairs already give distance eight with the two singleton hits.
- s=3: the six cross-pairs plus the three singleton hits suffice.
- s=4: four cross-pairs and four singleton hits suffice.
- s=5: at most six pair sums vanish. To see this, group the marks into negation orbits: zero pair sums are cliques on a repeated order-two value or edges of complete bipartite graphs between opposite distinct values. Four equal nonzero order-two marks would force the fifth to be zero by the sum constraint. Thus clique size is at most three, and on five vertices those components together have at most six edges. The four nonzero pairs and five singleton hits suffice.

The distance is exactly eight for either of the two binary weight classes from the lower bound. Stack copies of the full block for distances divisible by eight, and at most one extra block for all other distances (or use the earlier smaller banks for the remainder). This gives the asserted bounded gap without deciding every residue class. The phase here is a finite observation problem; no deterministic prime cancellation is deduced.
