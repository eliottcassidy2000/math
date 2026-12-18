# Mixed clocks 3q: four common-neighbor signatures and exact automorphism groups

The [finite 15-and-21 census](./first-25-composite-tournament-clocks-15-and-21.md) and [prime-power digit collapse](./first-25-prime-power-tournament-frame-collapse-general.md) are two different regimes. For every prime q≥7 with q≡3 mod 4, a direct graph invariant gives the four maximal-symmetry tournament types at order 3q and their automorphism groups. This also explains what the 21 replay is detecting.

## The four normalized rules and their receipts

Use Z/3 × F_q. Let R and N be the nonzero squares and nonsquares, and put m=(q−3)/4. Normalize the orientation on differences (1,0) and (0,R) to be positive, using the two multiplier signs independently. Let (+,+), (+,−), (−,+), (−,−) record the two signs on (1,R) and (1,N). These are all the maximal-symmetry multiplier frames; the allowed odd subgroup is {1}×R. The three rows of out-neighbor differences S_0,S_1,S_2 are respectively

| signs | S_0 | S_1 | S_2 |
|---|---|---|---|
| ++ | R | F_q | empty |
| +− | R | {0} ∪ R | R |
| −+ | R | {0} ∪ N | N |
| −− | R | {0} | F_q minus {0} |

For a shift (x,y) the common out-neighbor count is the sum of |S_i ∩ (S_(i−x)+y)| over the three rows. The exact answers are

| signs | x=0,y≠0 | x=1,y=0 | x=1,y∈R | x=1,y∈N |
|---|---:|---:|---:|---:|
| ++ | 5m+3 | 2m+1 | 2m+1 | 2m+1 |
| +− | 3m+1 | 6m+3 | 3m+1 | 3m+1 |
| −+ | 3m+1 | 2m+1 | 3m+1 | 3m+3 |
| −− | 5m+1 | 2m+1 | 2m+1 | 2m+3 |

For x=2 use symmetry in the two vertices, changing y to −y. To compute the table, for y≠0 use |R∩(R+y)|=|N∩(N+y)|=m and |R∩(N+y)|=|R|−m−1_(y∈R). The first identity follows by expanding the quadratic character indicator, including its zero correction: the correlation of χ(t) with χ(t−y) sums to −1, and χ(y)+χ(−y)=0. For the correlation, count w²=t(t−y) by factoring (2t−y−2w)(2t−y+2w)=y², with exactly q−1 solutions. The second identity takes the complement and the one shifted zero. The table's maxima distinguish the four types for m≥2. At m=1 the last two maxima coincide, but the multiplicities of the smaller value 2m+1 differ (2 versus q+1).

## Recover both coordinates from arrows in the mixed cases

The ++ and +− types are the two lexicographic products, C₃ over Paley(q) and Paley(q) over C₃, respectively. Their blocks are intrinsic by the [prime-layer module argument](./first-25-prime-power-tournament-frame-collapse-general.md).

For −+, score 2m+1 uniquely identifies pairs with the same second coordinate, so recover the horizontal triples. Between any two triples the minority arrows pair equal first coordinates; the majority arrow recovers the (reversed) Paley orientation on the triples. Thus a graph automorphism has one common permutation in the triples, a rotation of C₃, and one Paley automorphism permuting the triples. For −−, score 5m+1 uniquely identifies pairs with the same first coordinate, so recover the three vertical blocks. Between those blocks the minority arrows match equal second coordinates and the majority arrows recover the reversed directed triangle. Each block is itself Paley(q), and the cross-matching forces its relabeling to be common to all three blocks. Conversely these independent coordinate automorphisms work in both mixed cases.

Writing A_q=|Aut(Paley(q))|=q(q−1)/2, the respective automorphism orders are 3 A_q³, A_q 3^q, 3 A_q, 3 A_q. For the expression for A_q, apply the prime-degree [Burnside dichotomy, in its Burnside–Schur setting](https://academic.oup.com/blms/article-abstract/37/4/535/355160): a tournament automorphism group cannot be doubly transitive, so the Paley automorphisms are affine and its multipliers must preserve R. At q=7 this gives exactly 27783,45927,63,63.

As a separate broad count, at every odd squarefree order the arithmetic multiplier count is the unmarked count by [Muzychuk's directed-circulant theorem, Theorem 2.1](https://www.sciencedirect.com/science/article/pii/0097316595900314). With the [odd-multiplier enumeration](./first-25-cyclic-class-clocks-exact-tournament-frame-cost.md), this gives an immediate formula for all squarefree sizes. In particular, for 3q and r=v₂(q−1), it yields 2^(3·2^(r−1)−r) unmarked tournaments, so 16 at 15 and 4 at 21. The common-neighbor proof above is independent of that isomorphism theorem and gives the additional automorphism decomposition in the q≡3 mod 4 family.
