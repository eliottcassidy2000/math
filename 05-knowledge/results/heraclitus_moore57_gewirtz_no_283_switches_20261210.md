# The 283-switch Moore-57 Gewirtz board is impossible

December 10, 2026. In the [Gewirtz family-exchange case](heraclitus_moore57_gewirtz_switch_degree_defect_20261210.md), the number of switching tables is either 280 (a strongly regular switch graph) or **at least 286**. This rules out the first nonregular board permitted by the preceding defect argument. It does not rule out the 280-edge equality case or prove nonexistence of a degree-57 Moore graph.

Suppose the switch graph has 283 edges. By the earlier result its two high-degree vertices \(h,g\) have degree 13 and every other vertex degree 10. Use its nonnegative integral defect matrix
\[
 Z=(B^2+2B-8I-2J)/3,\qquad Z\mathbf1=12a+Ba,\qquad
 BZ-ZB=2(\mathbf1a^\top-a\mathbf1^\top),
\]
where \(a_h=a_g=1\) and all other \(a_i=0\). Partition the low vertices into \(P,Q,C,R\), according as they see only \(h\), only \(g\), both, or neither. Put \(e=B_{hg}\), \(c=|C|\), and \(z=Z_{hg}\). Then \(|P|=|Q|=13-e-c\).

## Every low vertex spends its whole defect toward the high pair

For a low vertex \(y\), write \(w_y=Z_{yh}+Z_{yg}\), and \(t_y=B_{yh}+B_{yg}\). The defect row sum is \(t_y\), so \(w_y\le t_y\). A vertex \(x\in R\) has zero defect row, and consequently exactly two common neighbors with each of the high vertices. Its commutator entries give
\[
                   \sum_{y\sim x}w_y=4.
\]
But also \(\sum_{y\sim x}t_y=4\), by counting those same common neighbors, with a common neighbor in \(C\) counted twice. Thus every neighbor of \(x\) satisfies \(w_y=t_y\).

Every vertex \(y\in P\cup Q\cup C\) has a neighbor in \(R\). Indeed if \(y\in P\) or \(Q\), the sum of its two common-neighbor counts with \(h,g\) is \(2+3w_y\le5\); this bounds the number of its low neighbors in \(P\cup Q\cup C\) from above. Since its only high neighbor accounts for one more edge, at least four neighbors are in \(R\). If \(y\in C\), the corresponding sum is \(3w_y\le6\), and it has two high neighbors, leaving at least two neighbors in \(R\). Hence all low vertices have \(w_y=t_y\), and nonnegativity forces every defect between low vertices to be zero. In particular an adjacent pair of low vertices has *no* common neighbor, and a nonadjacent pair of low vertices has exactly two.

## The resulting 12-by-12 design demands too many pairs

Summing the low-to-high defect entries now gives \(|P|+|Q|+2|C|=26-2e\). Computing the same total using the two high row sums, and removing the two diagonal entries and the two \(h,g\) entries, gives \(22+2e-2z\). Thus \(z=2e-2\). Since \(z\ge0\), the high vertices are adjacent and \(z=0\); their common-neighbor count \(c=3z\) vanishes. Both \(P\) and \(Q\) have size 12.

There are no edges within \(P\), since any two of its vertices already share \(h\), and no edges within \(Q\) for the same reason. For \(y\in P\), its common-neighbor count with \(h\) is therefore zero, so \(Z_{yh}=0\) and \(Z_{yg}=1\). Its common-neighbor count with \(g\) is \(2+3=5\). One is \(h\), and all four others must be in \(Q\). The reciprocal argument makes the graph between \(P,Q\) 4-regular. Each pair in \(P\) can have at most one common neighbor in \(Q\), since it already shares \(h\) and the low-low defect vanishes. Counting such pairs from their \(Q\) neighbors demands \(12\binom42=72\) distinct pairs, but there are only \(\binom{12}2=66\). This contradiction excludes 283. The exchange-edge count above 280 changes in multiples of three, giving the stated gap.
