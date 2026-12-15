# Tournament cycle marks have an exact odd/even entropy frontier

The [common-prefix rank polygon](https://github.com/eliottcassidy2000/math/blob/0d1974a80a5171248cb661664098b49570e204a5/research/ulam-optimal-common-prefix-entropy-rank-polygon.md) gives an exact information budget for one uniform linear mark model. For a uniformly random labeled tournament, the bank of all simple-cycle parities of each selected length has a polygon with at most two slopes. The second slope, when there is one, pays exactly for global reversal after vertex switching.

Fix n>=4. Encode each edge orientation by its bit relative to a fixed reference direction. The mark of an undirected simple cycle is the XOR of its edge bits. Replacing the reference just complements some marks, which does not change the information measure. This is not the indicator that the cycle is directed, and in particular not the indicator that a triangle is cyclic.

Give all cycles of each length the same nonnegative weight (possibly zero), and write W_o and W_e for the total weights on the odd and even banks. Let R=(n−1)(n−2)/2. For independent replicas, the optimal asymptotic marked-information score **per replica**, as a function of common report entropy per replica b, is the upper concave envelope of
```
(0,0),   (R−1, W_e),   (R, W_e+W_o).
```
It is continued constantly past R. The middle vertex is useful exactly when W_e>(R−1)W_o, and is collinear at equality. This result bounds nonlinear and randomized reports too. For fixed finite replica counts, it claims the envelope as an upper bound and exact realization at integral replica mixes, not necessarily every fractional budget.

## Which information do the two banks span?

Let V be the binary cycle space of the complete graph, and E its even-weight hyperplane. The rooted triangles are a basis of V. Adding two rooted triangles whose nonroot edges share a vertex gives a 4-cycle. Since the line graph of the complete nonroot graph is connected, these pairs span all even sums of basis vectors, which is exactly E. For each k>=4 the sum of two k-cycles can be any prescribed 4-cycle: arrange the two paths between its four marked endpoints, and reverse one path to switch the two connecting edges. The paths can be padded by the same k−4 additional vertices. Thus every even-length bank spans E, and every odd-length bank spans V, using additionally the presence of one odd cycle. For k=3 use the rooted-triangle basis directly.

The orthogonal complement of V is the vertex-switching space (the cut space). The orthogonal complement of E is that space plus the all-edges vector: every even cycle is unaffected by reversing the entire tournament, and every odd mark flips. Thus a complete even bank reads exactly the switching class up to global reversal. A complete odd bank reads the switching class itself. Both are on labeled tournaments; no permutation quotient is claimed.

## Why there are no extra breakpoints

For any k, choose a basis of the span of that length's cycle vectors from the bank, then randomly permute the tournament vertices. Transitivity makes every marked cycle occur with probability rank(bank)/size(bank). Any resulting basis has at most dim(U intersect span(bank)) members inside a proposed read space U. Thus the fraction of one bank retained is at most the corresponding intersection dimension divided by bank rank.

Write j=dim U and restrict to U≤V (outside coordinates provide no marked value). If U lies in E, its weight is at most W_e j/(R−1). Otherwise dim(U intersect E)=j−1, so its weight is at most W_o j/R + W_e(j−1)/(R−1). If the middle vertex lies below the origin-to-total line, both bounds lie below that line. If it lies above, then for j<=R−1 the second bound is no larger than W_e j/(R−1), since W_e/(R−1)>=W_o; at j=R there is only the full space. The three displayed points are all attained by the zero space, E and V. Applying the common-prefix rank-polygon theorem proves the claim.

Example: on four vertices there are four triangle marks and three quadrilateral marks. Give the former weight 1 and the latter weight 3. The frontier goes from (0,0) to (2,9) to (3,13): the first two independent marks recover every quadrilateral parity while giving no information about any individual triangle parity. The last bit lifts the reversal ambiguity. With unit weights on both banks the middle corner disappears.

Cycle enumeration through n=8 confirmed every stated rank for each eligible length. For example at n=8 the ranks are 21 for lengths 3,5,7 and 20 for lengths 4,6,8. This is a symmetric exact model for tournament marks; it is not an assertion that the actual Witt charts admit this quotient or that all tournament statistics can be read this way.
