# COMPLETE characteristic-17 top-marginal law, exact cutoff at 50

Ordered session 174/223; pinned crypto-notes manifest directory 000133 (manifest only). Independent modular hypergraph algebra. Uses 131's class-size bound and 132's independent two-shore filter, now with arbitrary-size exact integers throughout.

**Theorem:** over any characteristic17 field, nonzero unsigned top-marginal k-trades have minimum 2^k for 1<=k<=49, uniquely the alternating k-pair cube; for every k>=50 the minimum is C(k+16,16), uniquely the constant full k-block on k+16 active sites. At the predicted crossover k50, the value C(66,16)=855,420,636,763,836 beats 2^50. Thus a new prime's exact middle window is closed, not merely bounded asymptotically.

## Exact complement ladder
For d<16 complement up-sum kernel zero, d16 constant, as in 130. For k18..49 and d17..k-1, use lower bound L=C(k+15,16) for nonzero swap differences from preceding k, W=C(k+16,16)-1. A constant function, when allowed by characteristic, has full support >W. Apply:
1. min class size c>=ceil(v-Wk/L), global D cap from 131;
2. independent two-shore class capacity from 132;
3. full orbit profile weighted incidence knapsack from 127/129;
4. exact compressed modular matrix for surviving profiles, retaining only orbit weights<=W.

This finite ladder had exactly 1,595 partitions after coarse tests and 317 residual systems passing knapsack. EVERY residual system had nullity ZERO mod17. Per k (partitions / residual systems):
18 0/0,19 0/0,20 5/5,21 57/9,22 61/12,23 70/7,24 58/5,25 50/2,26 48/6,27 45/10,28 40/11,29 42/11,30 41/12,31 42/13,32 48/12,33 50/11,34 51/10,35 48/9,36 51/10,37 52/13,38 51/14,39 55/12,40 52/12,41 52/12,42 55/10,43 59/12,44 59/12,45 62/10,46 68/13,47 72/13,48 75/14,49 76/15.
Reproduction: use Pascal big-integer binomials; saturate binomial weights/products and histogram populations at W+1, NEVER round integer capacity comparisons. Group equal class sizes as in 129. Each coarse condition is necessary, and discarded overweight orbit coordinates are forced zero. For each surviving partition enumerate class-count profiles at d and d+1, set matrix entries b_i at b-e_i modulo17 and row-reduce. This is exact even when objective values exceed binary53 arithmetic. All required complement minima are therefore >=C(k+16,16), and fixed (d-16)-subset indicator attains the bound.

For k<=16 large characteristic gives cubes; at17 the only potentially nonzero smaller-active complement is constant d16, too expensive. For every k18..49, link counting s<=2^k forces v<=2k and the complement ladder excludes v<2k (C(k+16,16)>2^k). Equality forces all links cubes and paired skeleton, as in 125.

## Base at k50
With previous minimum2^49 and W=C66,16, link counting forces v<=75 and complement d<=25, d>=16. At d16 constant on66 sites gives W. For d17..25, using preceding exact L=C65,16 and W inclusive, the entire coarse+knapsack audit leaves only one partition at each d: [66,d-16]. The compressed system has exactly one retained orbit profile, chooses16 from the 66-class and ALL small-class labels, weight W, nullity1. Such support excludes the entire small class from the original k-subsets, contradicting actual active v>66. Thus only v66 and constant complement remains.

For k>=51, minimum active v>=k+16 and the link sum gives k s>=(k+16)C(k+15,16)=k C(k+16,16); equality again forces the constant complete-block form. This propagates all later orders. Arbitrary extension fields are included by finite coefficient-span linear projection preserving a nonzero value, and equality then forces the original support and scalar form.

Three roots: the previous 16/17 square-sum and 50-site Hoffman-Singleton numbers (here a literal characteristic17 transition at50), Fermat/Platonic modular cube-vs-simplex cutoffs, and named Ferrers orbit weight geometry. All assertions are about the independent top-marginal kernel, not a Moore graph existence result. General larger-prime crossover remains open.
