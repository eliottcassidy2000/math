# When mixed precision factors into field polygons

The [subgroup polygon](project11-mixed-depth-prefix-subgroup-polygon.md) is the exact common-report envelope in a finite additive fiber. There is a shortcut for a free coefficient frame at a good prime: solve field problems on each digit layer and lift their answers simultaneously. The lift is essential.

Let G=(Z/p^h)^r, and let f_i be the integer row a_i read modulo p^{d_i} with 1≤d_i≤h. Assume every subset of the rows has the same rank over Q and F_p. This holds for a totally unimodular matrix at every prime and for any fixed integer row matrix outside finitely many primes. Let C_j be the field rank polygon of the active rows {i:d_i>j} with their original nonnegative weights, j=0,…,h−1. Use base p entropy and let r_j denote field rank. Then the mixed-depth envelope is the upper boundary of the Minkowski sum of the C_j (allowing unused budget). In particular its slopes are the sorted multiset of the field-layer slopes. A single subgroup of the native p-power frame realizes each price-supported optimum, with no field splitting of the actual witness.

## Upper bound from the subgroup filtration

For K≤G define U_j to be the leading digits at level j of K∩p^jG in p^jG/p^{j+1}G≅F_p^r. Then U_j⊆U_(j+1), since multiplication by p transports a leading digit to the next layer. The graded-index calculation gives

    b(K)=Σ_j (r−dim U_j).

If f_i acts nontrivially on U_j and j<d_i, then f_i(K) contains an element of exact valuation j. In the cyclic output group it therefore contains all subsequent output digits. It follows that

    y(K)≤Σ_j Σ_{i:d_i>j, a_i|U_j=0} w_i.

At price λ, each summand minus λ(r−dim U_j) is at most max_S (w_j(S)−λ rank_Fp S), where w_j sets inactive prices to zero. This proves one inequality for each supporting line, including λ=0.

## One integral lift attains all the layer optima

At fixed price λ use the inclusion-largest maximizing subsets S_j for w_j(S)−λ rank(S), on the common ground set of all rows. They are well defined by submodularity of rank. Since w_j≥w_(j+1) coordinatewise, S_j⊇S_(j+1): for a maximizing earlier X and later Y, replacing (X,Y) by (X∪Y,X∩Y) cannot lower the sum of objectives, by rank submodularity and the weight difference on Y∖X. Largest choice at the earlier layer gives the inclusion.

Use L_j=ker_Zp(a_i : i∈S_j), a nested increasing sequence of saturated submodules of Z_p^r. The good-rank assumption ensures each L_j reduces onto the full field kernel of those rows (a rank-sized minor is a p-unit; dependent equations add no constraints). There is a common integral basis adapted to all L_j: each inclusion of saturated free modules over the DVR splits. Now take

    K = (Σ_j p^j L_j + p^h Z_p^r)/p^h Z_p^r.

In the adapted basis its leading-digit spaces are exactly L_j mod p. By maximality of S_j it contains every row in its field span. For active i, if i∈S_j then all earlier lattices L_t, t≤j, annihilate the actual integer row a_i, so f_i(K)⊆p^{j+1} in that output. If i∉S_j, field closure guarantees nonzero evaluation on L_j mod p and supplies an element of exact valuation j. Hence the upper bound for y(K) is an equality, as is the layer bound for b(K), and the supporting lines agree. The same argument proves the result for any translate of the original finite witness group, provided the distribution is uniform on it.

## Why the repeated-prime integral comparison matters

At a bad prime the shortcut need not work. Take G=(Z/4)^2 and two equally valuable depth-two marks x and x+2y. Modulo 2 they agree, so two naive field layers say budget 2 bits should retain all 4 weighted bits. But the joint image is the pairs with equal parity, of size 8; any report preserving both marks must have entropy at least 3 bits. This is a genuine extra digit on the same old integral frame, not an extra independent choice. Smith indices on the actual joint rows detect it.

In the tournament comparison analogy, edge differences a_(uv)=e_u−e_v, with either orientation, constitute a totally unimodular row system. Thus pricing marked potential differences on a supplied tournament chart is exactly a sum of graphic-rank polygons of the threshold subgraphs of retained precisions. Arbitrary Smith charts after enforcing the arithmetic equalizer need not retain this property. The source-side test is therefore concrete: locate the common coefficient frame first, then check whether its marked row matroid has good reduction at the prime in use. This establishes a fast special case, not existence of the absolute-shtuka joint frame.
