# Arbitrary moving partitions into elevens or fives

**PROVED conditional on existence, with a small FINITE-EXACT calculation.** At any root of a diameter-two degree-57 Moore graph, choose separately at each of the 3,192 leaves a partition of the other 55 slots in its branch into five sets of eleven. On at least **43 unordered branch matchings**, some leaf's partition fails to map to the partner's partition. The same conclusion holds for eleven sets of five. A matching counts only once even if it fails at many of its 56 leaves. Both the order of the sets and the permutations within them are free.

More strongly, delete any 42 branch matchings. At **every** starting leaf, the closed transports fixing that leaf preserve no nontrivial equal partition of the other 55 slots. This sharpens the [nonaffine conclusion](../moore57_overlap_20261227/MOVING.md) in the permitted transitions, with a different deletion budget. The 43 is a lower bound, not a claim of optimality.

## A cancellation bound for small blocks on all 56 slots

Write $P_{ij}$ for the matchings from $j$ to $i$, with $P_{ii}=0$. Direct and two-step routes between any two different branches give all 56 targets exactly once from each source. Fix independently at each branch an equal partition of its 56 slots into blocks of size $b\in\{2,4,7,8\}$.

**Claim.** At least 43 matchings fail to carry these partitions to each other. Suppose at most 42 fail. There is a failure by [full holonomy](../moore57_eleven_20261227/HOLONOMY.md). There is also a clean branch incident to none, by the [all-affected bound for regular markings](../moore57_overlap_20261227/MATCH.md#two-leaves-of-the-failure-graph), marking the disjoint union of the block cliques.

Use the same-block matrices $T_i$, including their diagonal ones. With $A=(P_{ij})$, $T=\operatorname{diag}(T_i)$ and $C=AT-TA$, we have $AC+CA=-C$ since $A^2+A$ has blocks $56I$ on the diagonal and $J$ elsewhere. The nonzero blocks of $C$ correspond exactly to failures.

Let $t$ branches be affected, with $c=57-t$ clean. Choose an affected branch $j$ of minimum positive failure degree $d$, with failed neighbors $K$. Pull the partitions on $k\in K$ back to $j$ along $P_{kj}$, and denote the pulled-back block of $x$ by $B_k(x)$. Choose a block $U$ at $j$ split by at least one pullback. For every $x\in U$ put
$$
 w_k=C_{kj}e_x=P_{kj}(\mathbf1_U-\mathbf1_{B_k(x)}),
 \qquad n_k(x)=b-|U\cap B_k(x)|.
$$
The ternary vector $w_k$ has $n_k(x)$ entries of each sign. At every clean $i$ the $(i,j)$ equation gives
$$
 \sum_{k\in K}P_{ik}w_k=0.
$$

Choose $k$ maximizing $n_k(x)$, necessarily positive. Follow one positive slot of $w_k$ to each clean $i$. It must meet a negative from another $w_l$. For fixed $l$, each negative slot is available at most once, by distinctness of the routes $k\to i\to l$. Hence
$$
 c\le\sum_l n_l(x)-\max_l n_l(x)\le\frac{d-1}{d}\sum_l n_l(x).
$$
For the intersection sizes $a_r$ of $U$ with the blocks of one pullback, the average of $n_k$ on $U$ is $b-\sum_r a_r^2/b$. This is at most six for $b\le7$. For $b=8$ there are seven blocks, so the maximum is $27/4$, attained only at $(2,1,1,1,1,1,1)$ up to order. Thus
$$
 td\le84,\qquad 4(57-t)\le27(d-1),\qquad 1\le d<t\le56.
$$
The only integer profile is $t=10,d=8$, hence $c=47$ and $b=8$.

## Why the last profile fails

For each $x\in U$, integrality forces $\sum_l n_l(x)\ge\lceil47\cdot8/7\rceil=54$. The average is at most $8\cdot27/4=54$, so equality holds for every $x$, and every pullback has the maximizing intersection pattern on $U$. Each pulled-back block therefore meets $U$, so every other original block at $j$ is split as well. The same pattern holds on **all** original blocks.

Fix distinct $k,l\in K$. View the 56 routes from $k$ to $l$ in $j$ coordinates, by identifying their slots using $P_{kj}$ and $P_{lj}$. Call the nine routes other than the 47 through clean branches internal. From each slot they hit nine distinct targets.

Whenever $n_k(x)=7$, the available negatives in the other seven columns number exactly $54-7=47$. For any one positive slot of $w_k$, at each clean branch there is exactly one other negative there. No other positive can occur there since the sum is zero. The same argument applies with signs reversed. Thus the internal relation contains **every pair** from the positive set of $w_k$ to the positive set of $w_l$, and every pair between their negative sets, for this $x$.

* For any original block $U$ and any $y,z\in U$, choose $x\in U$ with $n_k(x)=7$, $x\ne y$ and $x\notin B_l(z)$. Six choices have $n_k(x)=7$, and the other restrictions remove at most three. Then $y,z$ are both positive in the respective pulled-back vectors. The internal relation therefore contains every full $U\times U$.
* Fix $x$ with $n_k(x)=7$ and a negative slot $y\in B_k(x)\setminus U$. All of $B_l(x)\setminus U$ must be internal targets from $y$. This set has size at least six, of which at most two lie in the original block containing $y$.

This requires at least $8+4$ distinct targets from $y$ on just nine routes, a contradiction. This proves the claim. The step using both rectangles requires the actual shared matchings, since the same internal relation must serve every $x$.

## From 56 slots to the other 55

Delete at most 42 matchings. The remaining branch graph is connected, and its closed group $H$ on 56 slots is transitive by the [retained route argument](../moore57_overlap_20261227/MOVING.md#2-convert-a-second-fixed-point-into-a-permutation). Suppose $H_x$ preserves a partition of the other 55 slots into five elevens or eleven fives.

If $H$ is imprimitive, take a smallest nontrivial block of size $b$. Transporting the block system by retained paths is well defined because the closed group preserves it. This gives markings with at most 42 failures. The claim rules out $2,4,7,8$ and the [balanced-split bound](../moore57_overlap_20261227/MATCH.md) rules out 28. Only 14 remains. The setwise block stabilizer acts primitively on the block by minimality. All [degree-14 primitive actions](https://github.com/gap-packages/primgrp/blob/4ce779157c2a89b2ef513caf1efb2afb905baf2b/data/gps1.g#L95-L100) are doubly transitive. Hence $H_x$ has a 13-point orbit inside this block. It meets equally many points in each partition class it touches. Neither a single class of capacity at most eleven nor thirteen different classes are available.

If $H$ is primitive, use the [degree-56 catalogue](../moore57_eleven_20261227/HOLONOMY.md#from-the-graph-to-the-even-gewirtz-case). Alternating and symmetric groups have primitive point stabilizer actions on the remaining 55. For every other entry $H_x$ has a ten-point orbit on which it acts primitively.

* In the two actions on triples of eight letters, take the ten triples disjoint from the starting triple. The induced action is the full symmetric group on the remaining five letters acting on pairs by complementation. Even in the alternating case any parity adjustment can be made inside the starting triple. The pair action is primitive since either nontrivial invariant adjacency relation, intersection or disjointness, gives a connected graph.
* For the five Gewirtz groups, take the ten neighbors of $x$. Already the smallest projective subgroup acts doubly transitively there by its point stabilizer. The [checker](check_transitions.py) generates the 20,160 elements from the six elementary generators of the [prior model](../moore57_eleven_20261227/check_gewirtz.py). The 360 fixing label zero carry a fixed ordered neighbor pair to all 90 ordered distinct neighbor pairs. This subgroup belongs to all five actions.

Intersect the proposed classes with this ten-point orbit. Primitivity leaves only one class or ten singleton intersections. In the first case the class must have size eleven and its remaining point is fixed, impossible by [the no-second-fixed-point theorem](../moore57_overlap_20261227/MOVING.md#2-convert-a-second-fixed-point-into-a-permutation). In the second case there are eleven classes, and the unused class gives an invariant set of five. This is impossible because the remaining orbit sizes are 15 and 30 in the triple actions, or 45 in the Gewirtz actions.

Finally, if at most 42 matchings failed for moving partitions at individual leaves, deleting them would force every closed walk fixing a starting leaf to preserve its partition. This contradicts the stabilizer result. By the [split-pair count](../moore57_overlap_20261227/MOVING.md#4-what-is-lost-at-a-particular-pentagon), each failed transition of block size $s$ splits at least $2(s-1)$ within-block pairs. Counting one orientation per matching gives at least **860** split-pair incidences for elevens and **344** for fives. A particular incident pair can contribute at more than one matching.

Run `python3 -B check_transitions.py` here with assertions enabled to check the two finite calculations. The argument constrains transitions and does not decide Moore graph existence.
