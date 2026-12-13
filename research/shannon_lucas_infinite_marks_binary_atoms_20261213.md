# Asymptotically optimal marks are exactly infinite binary partitions

Consider the independent serial-path pricing model. Normalize the total path price to 1, and let f_i>0 be the price fractions of the fixed k paths. Let D_n be the smallest adaptive surcharge per lie with at most n primitive pieces. Equivalently, in increasing price order a feasible piece has price at most D plus the total of its predecessors. An unsorted order satisfying those inequalities is also sufficient: swapping an adjacent inversion preserves both inequalities. This is the order criterion used in [the finite unequal-price searches](https://github.com/eliottcassidy2000/math/commit/9172c08c52370b218ecba21aacbe9ac0dc052636).

**Theorem.** The sequence 2^n D_n decreases to a finite limit L≥1. And L=1 **if and only if** the infinite binary atoms 2^(-1),2^(-2),… can be split among the paths so that path i gets total f_i. Equivalently, one can choose binary expansions of the f_i, including either representation at a dyadic endpoint, with the 1 positions partitioning the positive integers. Thus:
- Every two-path instance approaches the ideal geometric surcharge, even if there is no exact finite resonance.
- For incompatible prices, a multiplicative gap above the geometric bound persists for every sufficiently large mark budget. For instance, if every f_i<1/2, the first binary atom has nowhere to go.
- For a compatible rational instance, the multiplicative gap tends to zero exponentially in n. This does not say that finite exact attainment occurs at every n.

## One more mark halves the surcharge

Given a feasible increasing list at D, place a fresh piece of price D/2 first and take that much off the last, largest piece of its path. The largest is ≥D for the optimal D (and the construction works whenever it is ≥D/2). Before reaching the last piece, the prefixed amount compensates exactly for replacing D by D/2; the last piece has only become smaller. Re-sort by adjacent swaps if needed. Therefore D_(n+1)≤D_n/2. The geometric bound D_n≥1/(2^n−1) gives the limit.

## Necessity: recover the atoms from the tail sums

Suppose 2^n D_n→1. Take a minimizing list in descending order, padding with zero pieces if necessary; let S_(j+1) be the total remaining after the first j. Iterating the local deficit inequality in both directions gives
```
2^(-j)−(1−2^(-j))D_n ≤ S_(j+1) ≤ (2^(n−j)−1)D_n .
```
For each fixed j, both bounds tend to 2^(-j). Hence descending piece j tends to the atom 2^(-j). Pass to a diagonal subsequence of labelings stabilizing the path of each piece. For a fixed number of largest pieces the limits are their assigned atoms. The remaining total tends to 2^(-j), which vanishes as j grows. Thus the entire atom allocation has precisely the desired path totals.

## Sufficiency: fill the residual mass only where it belongs

Given a compatible assignment, retain the first n atoms and normalize t=2^(-n). Build them from smallest to largest; every atom has exactly t as its difference from the sum of all smaller retained atoms. Path i has m_i(n) marked atoms and a remaining price R_i(n) between zero and t. Once n is large all paths have m_i(n)>0. Add R_i(n) to its existing pieces, distributing this increment geometrically in order of increasing atom size *on that path*. These increments alone have surcharge R_i(n)/(2^m_i(n)−1), since a geometric list attains equality at every primitive mark. The increments on the other paths can only add to the predecessor sum. Hence
```
D_n ≤ 2^(-n) + max_i R_i(n)/(2^m_i(n)−1).
```
A path with finitely many atoms has R_i(n)=0 eventually. For every other path, m_i(n)→∞, so the upper and lower bounds have ratio tending to one. If f_i is rational and its chosen expansion has infinitely many ones, eventual periodicity gives a positive linear rate of growth of m_i(n), proving the exponential convergence assertion.

For two paths, assigning one any binary expansion automatically sends the unused atoms to its complement. This includes dyadic ratios where the exact finite geometric partition is impossible by the [finite resonance criterion](https://github.com/eliottcassidy2000/math/commit/9455a1399d6d1fdcbb532d51d796da3405ecebe3). For k equal paths the known exact shared-mark rule gives L=2^(k−1)/k; e.g. three equal paths have L=4/3. The finite resonance, asymptotic resonance, and incompatible cases are therefore distinct. This is an observation-design theorem for the independent-path model, not a claim of access to arbitrary priced prime marks.

## Exact limit even for incompatible path prices

An equivalent infinite variational formula is
```
L = min over marked infinite lists sup_j [2^j sum_(l>j) w_l],
```
where the list is nonincreasing, sums to 1, has the prescribed path totals, and every w_j is at most its entire later tail. In any such list the quantities inside the supremum are nondecreasing by that last inequality.

For the lower direction use diagonal compactness on both prices and path labels of finite optimal descending lists: the tail bound S_(j+1)≤2^(−j) 2^nD_n gives uniform tightness, so all path totals and the limiting inequalities survive, and the limit list has supremum ≤L. Conversely truncate a candidate after n terms. Its deficits are at most its removed total T_n. Fill each path's removed mass R_i≤T_n only into that path's existing marks, geometrically as above. Paths with finitely many positive entries have residual zero from some n; all others have indefinitely many positions. This gives D_n≤T_n(1+o(1)) and hence L≤sup_j 2^j T_j for every candidate. This also proves attainment of the minimum, not only an infimum.

For example the largest piece cannot exceed the largest old path fraction, so L≥2(1−max_i f_i); this is a quick strictly positive normalized gap when the first binary atom has no possible path.
