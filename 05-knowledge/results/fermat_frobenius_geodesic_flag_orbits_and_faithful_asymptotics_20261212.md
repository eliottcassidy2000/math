# Frobenius repair geodesics: flag orbits and two different faithfulness laws

Proved December 12, 2026. This continues the [weighted Dyck geodesic theorem](frobenius_seam_repair_geodesics_erdos_20261212.md) for the symmetric prime-cycle lattice. This is not the packet-permutation/reversal quotient, not the elliptic Tate lattices, and not a construction of absolute shtukas.

Fix maximal endpoints whose intersection has codimension m in each. In the quotient interval they correspond to perfectly paired spaces A and B of dimension m. A repair is (X,Y) with Y⊆ann(X). A shortest path starts at (A,0) and ends at (0,B), deleting a hyperplane from X or adding a line to Y. Let the geometric change-of-basis group be GL(B) acting on B and contragrediently on A, fixing the two endpoint spaces separately.

**Orbit dictionary.** Its orbits of ordered shortest paths are exactly the perfect matchings of the ordered 2m event times. Thus there are (2m−1)!! orbits. The up/down word marks earlier/later ends of pairs. In a split interval an orbit is faithful in the interior if and only if its matching has no proper closed initial interval. These orbits are not counted by either the number of Dyck words or the number of packet-label orbits. For m=2 there are three geometric orbits, two faithful (but at p=3 the corresponding labelled counts are 20 and 16).

Deleting from X accumulates the complete flag E_i=ann(X_i) of B. Adding to Y accumulates another complete flag F_j. Two flags up to simultaneous basis change have relative permutation π, characterized by dim(E_i∩F_j)=#{a≤j:π(a)≤i}. One proof chooses a vector for each new one-dimensional increment in the two-dimensional table of intersections: the successive quotients contribute one in each row and column, and the selected vectors form a common adapted basis. The condition F_j⊆E_i says that every opening index π(1),...,π(j) has already occurred. Thus match closing j to opening π(j); conversely any perfect matching yields the Dyck word and its permitted permutation. Up/down events are not relabelled by the group. A return to zero is exactly a closed prefix, as desired.

## Uniform labelled paths: early loss is exponentially rare

Put q=1/p, M=m(m−1)/2, and let A_m be the sum over Dyck paths of the product of [h]_p over downsteps at heights h. The complete flag factor [m]_p! cancels in probabilities. The classical weighted matching interpretation can be compared with [Kasraoui–Zeng](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1r33).

For a Dyck word let d be the number of ordered pairs consisting of a downstep before an upstep. At a closing step, the number of upsteps still unseen is its contribution to d. Thus sum(h−1)=M−d. The d's are partition areas in the staircase (m−1,m−2,...,1): record for each closer the number of unseen openers. The resulting list is nonincreasing with i-th term at most m−i, and conversely such a list recovers the word. Since [h]_p=p^(h−1)(1−q^h)/(1−q),

    A_m / [p^M (1−q)^(-m)]
        = sum over those staircase partitions λ of q^|λ| product_down(1−q^h)
        -> 1.

For fixed λ, all early closings before the final opener have height ≥m−2|λ|: the first close follows at least m−|λ| opens and the number of early closes is at most |λ|. Later closings sweep down consecutively. The product tends to (q;q)_infty=product_{h≥1}(1−q^h); the finite sum is dominated by the convergent ordinary partition series at q. In the limit that series is 1/(q;q)_infty and cancels. It also follows that the full deficit partition converges in distribution to the probability of λ equal to (q;q)_infty q^|λ|. In particular the single mountain word has limiting probability (q;q)_infty, strictly between zero and one. The labelled count, including the flag factor, is asymptotic to (q;q)_infty p^{m(m−1)}(1−q)^(-2m).

Let R_m count Dyck words with at least one proper return, with these same weights. Factoring at a return gives an upper bound sum_{k=1}^{m−1} A_k A_{m−k}. Taking a size-one first or last component gives a lower bound 2A_{m−1}−A_{m−2}. The terms with 2≤k≤m−2 are o(A_{m−1}): the normalized A_j above is bounded above and below by positive constants (the mountain alone supplies the lower bound), and the exponent reduction is k(m−k)−(m−1)≥m−3. Therefore R_m~2A_{m−1}. Uniform labelled shortest paths in a split interval have

    Pr(early loss of faithfulness) ~ 2(1−q) q^(m−1).

## Uniform geometric orbits: early loss is only polynomially rare

The same first-return argument applies to T_m=(2m−1)!! equally weighted matchings, but now T_{m−1}/T_m=1/(2m−1). The ratios T_k T_{m−k}/T_m for 2≤k≤m/2 decrease; consecutive ratio is (2k+1)/(2(m−k)−1), bounded away from one for k≤m/4. The tail beyond m/4 is exponentially smaller than the k=2 term. Thus the remaining interior sum and the overlap term are O(m^(-2)) and

    Pr(early loss of faithfulness) = 2/(2m−1)+O(m^(-2)).

The two models use precisely the same faithfulness test and differ only in whether one samples labelled paths uniformly or gives every relative-flag orbit equal weight. In nonsplit intervals all stages retain a nonzero seam regardless of the word; the failure estimates are for split intervals.
