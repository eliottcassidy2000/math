# A named matching veto when each chart class can cover at most two shifts

The [simplex cap and shared-prime energy](https://github.com/eliottcassidy2000/math/blob/052be7602a4d9f99202290813a0ae4dc3b22b3d5/research/bsd-height-packing-simplex-and-shared-prime-energy.md) put finite bounds on how many candidates one forbidden class can contain. In the cap-two regime another loss comes from overlap between different classes, even when each class individually passes and the shared-prime energy does not rule out the combined incidence count.

Let X be a list of N distinct candidate shifts. Let B_p bound the number of forbidden classes at flagged prime p, and B=sum B_p. Suppose it has been certified that each forbidden class hits at most two candidates. Form a labelled edge between i and j with label p whenever they could both hit the same forbidden class there. The cheapest safe superset of the allowed edges is obtained by retaining pairs with

    Q(u_i−u_j)+C_E ≥ k_p log p.

It can be tightened by testing pair equality in the named p-reduction register and whether the common value is a target. For each p retain any superset of the genuine allowed edges. Define M to be the maximum size of a matching in which every edge has one of its available labels and label p is used at most B_p times. Then the number of candidates that can be covered is at most min(N,B+M).

**Proof.** For each covered candidate, assign it to one actual forbidden class that hits it. Each class receives zero, one, or two candidates. The classes that receive two yield a matching because assignments are disjoint. Its p-labelled edges use at most B_p classes. If m₂ classes receive two, the covered count is the number of used classes plus m₂, at most B+M. In particular B+M<N certifies a safe rational shift. An unlabelled maximum matching or the size of any vertex cover of the union graph is a valid and sometimes cheaper upper bound on M.

This is exact for the *relaxed* model in which singletons can be placed freely and any allowed labelled pair can be used as a doubleton, independently of every other class. Choose M disjoint admissible pairs and spend the remaining B−M slots on distinct uncovered vertices. In actual reduction lists singleton permissions and the requirement of distinct residue classes can lower the maximum; they cannot compromise the veto. Unlike a proposed incidence pattern, the assigned pairs cannot share a candidate even if all their pairwise height bills are individually affordable.

Example: four candidates, two forbidden classes, all possible doubletons incident to one candidate. A separate local cap of two per class allows nominal coverage four. But all allowed edges have a common vertex, so M≤1 and at most three candidates are covered. The geometry is possible with the height-metric relaxation: in the Euclidean interval [−R,R], put one point at −R and three distinct points very close to R. A squared separation threshold strictly between 3R² and 4R² gives exactly that star and ensures the cap of two.

This is the same distinction as matched repair arcs versus counts of usable arcs in the Petersen seam: an incident edge is a possible saving, but two incident savings cannot both pay for distinct assignments. Here the transfer is an elementary matching bound, not an estimate for the augmented BSD global section family.
