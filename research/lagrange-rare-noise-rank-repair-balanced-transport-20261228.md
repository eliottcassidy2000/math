# A graph-distance formula for the rare-noise neutral-motif exponent

The [rare-noise rank law](https://github.com/eliottcassidy2000/each-problem/commit/59f8604d7185274137f4e38b54d2e814146702e2) defines k(F): the minimum sum of absolute integer score corrections for which a compatible latent order becomes strictly ordered after subtracting its unit-height potential. For a connected bipartite mark F, put h=|V(F)| and m=floor(h/2). Then

    k(F) = floor(h²/4) - max_{A ⊔ B, |A|=|B|=m} min_{bijections p:A→B} sum_{a∈A} dist_F(a,p(a)).

If h is odd, one vertex is left unmatched in the outer maximum. This eliminates the enumeration of all latent orders. It computes the exponent, not the coefficient of its first power. Nonbipartite connected marks have no compatible order.

## Sort heights, then take a median

Every compatible order has an integral height H with |H(u)-H(v)|=1 on each edge of F. For any given such H and any strictly increasing proposed list of corrected positions, the total absolute cost of matching the uncorrected positions -H to that list is minimized by matching them in sorted order. This is the uncrossing inequality |a-c|+|b-d| <= |a-d|+|b-c| for a<=b and c<=d. Sorting -H gives a legal latent order, since adjacent vertices have unequal heights and the greater height wins. Thus for any one height profile the best order can be taken to be its height order, with arbitrary tie permutation.

Write t_1<=...<=t_h for the sorted list of -H. Connectedness implies successive gaps are zero or one. Write the corrected positions as i+y_i; strict integer increase is exactly y nondecreasing. Let x_i=t_i-i, a nonincreasing integer list. For any nondecreasing y, pair positions i and h+1-i. The two errors have sum at least x_i-x_(h+1-i). Equality in all those pairs (and zero error at an unpaired middle index) is attained by a constant y chosen as any integer median of x. Thus the minimal cost for H is

    sum_{i<=m} [(h+1-2i) - (t_(h+1-i)-t_i)]
      = floor(h²/4) - sum_v |H(v)-median(H)|.

It remains to maximize the last spread over the height profiles.

## Unit-height profiles suffice for the transport dual

Allow arbitrary real 1-Lipschitz functions on the graph, pinning one vertex to zero. Their polytope is bounded by connectedness. Median spread is the maximum over disjoint A,B of the displayed sizes of sum_A H - sum_B H, so its maximum is attained at a vertex of the polytope. At such a vertex the tight edges (differences of magnitude one) must connect: otherwise shift a non-root tight component by a small positive or negative amount, preserving all inequalities, contradicting extremality. Along the tight spanning tree all heights are integers; their parity is the bipartition parity because F is bipartite. Every edge therefore has an odd difference bounded by one, hence absolute difference exactly one. So maximizing over all real 1-Lipschitz functions did not increase the optimum.

Finally, for fixed disjoint A,B, maximizing sum_A H - sum_B H over 1-Lipschitz H is the finite transportation dual for unit mass at each site and graph distances as costs. Equivalently send one unit from every A to B in an undirected unit-edge-cost flow; edge-flow dual constraints are |H(u)-H(v)|<=1. By integral flow and shortest paths this is the minimum cost of a bijection. Taking the maximum over A,B proves the formula.

## Examples

For K_(a,b), distance is one across its bipartition and two within it between distinct vertices. In an even matched set of size 2m with c vertices on one bipartition, exactly min(c,2m-c) pairs can be assigned across bipartitions, regardless of the split into A and B (match each cross direction greedily). The remaining pairs cost two. Thus minimum cost is max(c,2m-c). At odd order choose the omitted vertex from the smaller side to maximize this cost. In both parities:

    k(K_(a,b)) = floor((a+b)²/4) - max(a,b).

This includes K_(1,3) with k=1, C4 with k=2, and K_(2,3) with k=3, matching the independent rare-noise replay. A path has zero cost by consecutive heights. Conversely zero cost requires all heights distinct, so a connected zero-cost graph is a path. The transport maximum is a balanced partition problem, not a claim of polynomial-time evaluation for arbitrary F.

## Even cycles: a tent bound

For the cycle C_(2m), m>=2, the maximum median spread is ceil(m²/2), so k(C_(2m))=floor(m²/2). Distance from one vertex attains equality (the sorted heights contain 0 and m once and each intermediate level twice).

To bound an arbitrary unit-height profile, center it at the midpoint of its two middle heights. If this midpoint is a half integer, there are m positive and m negative sites. Each run of L same-sign sites is bounded in absolute height by the tent min(i,L+1-i)-1/2, since the adjacent opposite sign bounds both ends. This sums to (L²+[L odd])/4, a superadditive function of L. Each sign contributes at most one such tent of length m, and the combined bound is ceil(m²/2).

If the midpoint is an integer, there are at least two zero sites and each sign has at most m sites. A run of L sites now contributes at most g(L)=floor((L+1)²/4), the full integer tent. It is superadditive and its first differences are nondecreasing. Given the two sign counts at most m and total at most 2m-2, their sum of tent bounds is at most g(m)+g(m-2)=ceil(m²/2). This proves the bound in both cases. Exhausting all balanced signed edge words of cycles C4 through C16 gives costs 2,4,8,12,18,24,32, in agreement with the proof.
