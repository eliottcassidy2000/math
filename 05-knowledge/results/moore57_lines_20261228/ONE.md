# One local exchange determines the four parallel classes

**PROVED.** On any completable 53-branch exterior, one suitably chosen doubled $E_7$ exchange over $\mathbb F_{71}$ recovers all 224 lines and hence the four erased branches. Choosing it deterministically takes just **one auxiliary four-slot reading**. Alternatively one can use no auxiliary reading and choose branches randomly as specified below. The probability that this recovery procedure stalls is less than $1/508$. The bound holds even with an arbitrary starting pair and an arbitrary first receiving branch.

These are calculations on a given exterior, with the entire missing-pair graph $M$ available. One exchange entails a vector of 2,968 field values and local graph operations. This result does not supply a missing permutation table for free. The innovations over [five exchanges](FIVE.md) are to use the recovered internal neighbors immediately, to close intersections even at a point incident with only two known lines, and to count the growth of **nested** closed sets.

## 1. What one vector supplies, even when there is cancellation

Assume a completion for the recovery proof. Use [the signed tree conventions](E7.md). The 14 slots of the tree carry the seven weights
$$
                21,-42,14,-28,-18,-12,24
$$
and their negatives, assembled into a contrast $w$. The product of seven swaps sends $(X+8I)w/15$ to $(X-7I)w/15$ on the full leaf space of contrasts. This exchanges the roots $14,56$ of the changing Fibonacci coordinate. On the erased branches the two vectors both restrict to $N^tw/15$.

We can read a line's value in $N^tw$ at every one of its edges by taking the plurality of $(4I+M)w$ on the two ends and their common neighbors. [The margin](E7.md) is at least two. For each nonzero value there are at most 30 lines carrying it. At some point of each such line there is no second line of that value. Thus grouping the 52 incident edges with that value there recovers the entire line, as in [the single-probe calculation](FIVE.md).

Every one of the 14 slots has at least three of its four lines recovered this way. Indeed the only possible nonempty cancellations are the two **disjoint** triples $\{2,7,-5\}$ and $\{-2,-7,5\}$. A triple can be on only one line. So any touched line with value zero is recovered at a slot with three known lines by taking its remaining 52 neighbors and the slot itself. No cancellation exclusion is needed when choosing the tree.

## 2. Two operations on a set of recovered lines

Both operations use only the uncolored lines obtained so far and the exterior graphs $L,M$. Their correctness here is conditional on completion. There is a separate [unconditional sufficiency test](COLOR.md) at the end.

* **Internal neighbors.** For each recovered line $C$, take all points outside $C$ with no $L$-neighbor on $C$. This is $A_C$ of [uncolored recovery](COLOR.md), the disjoint union of the three lines adjacent to $C$ in the internal cubic graph $D$.
* **Intersections.** At a point $y$ with at least two known lines, remove their other members from its $M$-neighborhood. The remaining points form zero, one or two disjoint groups of size 52 from the remaining lines through $y$. In the latter cases put $y$ back into each recovered group to get the lines.

Here is the separation test in both operations. In a genuine geometry a point outside a line meets at most **three** of its points by $M$-edges, because the parallel line through the outside point misses it. Within $A_C$ two points on the same component line have at least 51 common neighbors. For two on different component lines, at most three common neighbors come from each of the three component lines, giving at most nine. The analogous bounds in the second operation are 50 and six. So a threshold of ten in the induced set suffices for both. One does not need the parallel classes for these operations.

Iterate until neither operation adds a line. On a genuine geometry this is the least set containing the seeds and closed under two rules. It includes every $D$-neighbor of each member and all four lines through any intersection of two members. In particular it is independent of the order and increases with its seed set.

## 3. A proper closed set and a strict enlargement

Let $S$ be a nonempty closed set and $f=N\mathbf1_S$. Closure under $D$ makes $S$ a union of connected components, each with equally many lines per class by the matching property. Write $|S|=4s$. The intersection rule gives
$$
             f\in\{0,1,4\}^{2968},\qquad
             (L+4I)f=4s\mathbf1.                                      \tag{1}
$$
The equation follows from $LN=J-N-ND$. It says the centered incidence vector is a $-4$ eigenvector if nonzero. Call the points with $f=4$ full.

A member $C$ of $S$ misses exactly three lines from each other class. All of these exceptions lie in $S$, since the cross-class disjointness graph is given by the off-diagonal support of $D+D^2$. Thus $C$ meets $s-3$ members of each other class. Each intersection is full, so $C$ has exactly $s-3$ full points. The entire set has $s(s-3)$ full points.

On the other hand, a line outside $S$ meets **all** $3s$ members of $S$ from its other classes. These intersections are distinct, or that line would have been included by the intersection rule. In particular
$$
       S\text{ proper}\quad\Longrightarrow\quad 3s\le53,\quad s\le17.
$$
If $S\subsetneq S'$ are closed, any line in $S'\setminus S$ has all these $3s$ intersections full in $S'$. Counting full points on it gives
$$
                        \boxed{s'\ge 3s+3.}                            \tag{2}
$$
In particular a closed set with $s\ge5$ has no strictly larger proper closed set.

There is also a useful initial condition. At a full point $v$, equation (1) gives $\sum_{z\sim_L v}f(z)=4(s-4)$. Therefore $v$ has at most $s-4$ full $L$-neighbors. Two adjacent full points force $s\ge5$. **Any proper closed set containing the stars of both ends of an $L$-edge is maximal and has at most thirteen full neighbors at each full point.**

## 4. Choosing the tree with one short reading

Use the connected node order $7,6,5,1,3,2,4$. Start with any ordered pair on node 7, then transport it to any other branch for node 6. Both corresponding slot pairs across these nodes are $L$-edges. Use the four-slot auxiliary contrast $w_0=24d_7-12d_6$. Its four nonzero values are distinct, and no nonempty subset using at most one endpoint per node sums to zero. The plurality and nonzero-star recovery in section 1 apply with at most 16 touched lines. Close those lines. They include every line at all four slots.

If this set is proper, its $s$ lies in $[5,17]$. Transport to node 5 so that the positive slot is outside the full points of the set. Of 52 choices, one branch is already occupied and at most two other choices create a forbidden contact with node 7, by uniqueness of a common neighbor and girth. At most 13 transport choices give a full point, so one can make the requested choice. If the set is already complete, use any admissible branch.

Finish the tree using arbitrary admissible fresh branches without extra contacts. The final exchange recovers all lines through the fourteen slots. Its closure contains the set from the first two nodes. When that set was proper, the new slot at node 5 forces strict growth, hence the complete set by (2). **The final recovery can start over from the single exchange** with no saved auxiliary lines.

## 5. Without a preliminary reading

After the first two nodes, choose uniformly among admissible receiving branches at each step. The counts below do not require independence between steps.

| Node being added | 5 | 1 | 3 | 2 | 4 |
|---|---:|---:|---:|---:|---:|
| Lower bound on available choices | 49 | 46 | 41 | 38 | 33 |
| Upper bound keeping the positive slot full | 12 | 12 | 12 | 11 | 12 |

The first row is the [girth count](FIVE.md) with the two cancellation exclusions removed. The second follows because the positive parent slot already has one full tree neighbor, or two when adding node 2, provided the tree has so far remained full in the initial proper closure. For failure, **all** later slots must stay in it. Multiplying conditional upper bounds gives
$$
      \Pr(\text{stall})\le
      \frac{12^4\cdot11}{49\cdot46\cdot41\cdot38\cdot33}
      =\frac{1728}{877933}<\frac1{508}.
$$

## Scope

With deterministic selection, any failed necessary step excludes the given exterior. In the randomized method a stall alone is inconclusive. In either version a proposed answer must actually be 224 transversal 53-cliques partitioning $M$'s edges. The [integer test](COLOR.md) then supplies the cubic adjacency and all four parallel classes, without requiring a separate guess. The procedure still starts with 1,378 matching tables on 53 branches. Existence of a passing input remains **OPEN**.
