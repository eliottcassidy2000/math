# Two-sparse probes over odd fields: a cut plus holonomy frustration

[Shannon's exact binary sparse budget](https://github.com/eliottcassidy2000/math/commit/221bb4eadb5cf03b03de369e753213fa070ef0b1) makes the distance of two-sparse readings the edge-connectivity of a graph with a marked reference. Over an odd prime field, two-sparse readings have an extra source of distance: a closed chain of gains can obstruct simultaneous zero readings even when no coordinate is zero.

Let the variables be in \(\mathbb F_p^r\). Normalize every two-coordinate probe as \(x_v-\lambda_e x_u\) with \(\lambda_e\ne0\), and interpret a one-coordinate probe as a pin at its vertex. Multiple edges and pins are allowed. For each nonempty vertex set \(U\), define \(f(U)\) to be the minimum number of internal edges that must be removed from the gain graph induced by \(U\) so that every remaining cycle has gain product 1. Inverse gains are used when traversing a backwards edge. Include no pins in \(f(U)\). Then the exact reading-code distance is
\[
 \min_{\varnothing\ne U\subseteq [r]}
 \bigl(|\partial U|+\#\{\text{pins on }U\}+f(U)\bigr).
\]
Indeed for a hidden difference with support \(U\), every crossing row and every pin on \(U\) is nonzero. The internal rows that vanish are a balanced gain subgraph, because following their equalities around any cycle returns the same nonzero value. Conversely every such balanced subgraph admits a nonzero assignment throughout \(U\), by assigning a nonzero root value in each component and propagating gains. Thus one can make as many internal rows vanish as the largest balanced subgraph has edges. This proves the exact minimum. For \(p=2\) every gain is 1, so \(f(U)=0\), recovering the cut law.

## Five readings beat the binary six-reading budget

For three components and distance 3, **five** two-sparse readings suffice over every prime \(p\ge5\), compared to six over \(\mathbb F_2\). Use
\[
 x_2-x_1,\quad x_2+x_1,\quad
 x_3-x_1,\quad x_3+x_1,\quad
 x_3-\lambda x_2,\qquad \lambda\notin\{\pm1,0\}.
\]
Singleton supports are detected by at least three rows. Every support of size two has at least three crossing rows. On full support, at most one row from each parallel pair vanishes; if one from each pair vanishes, the coordinate ratio \(x_3/x_2\) is \(\pm1\), so the final row cannot vanish. Hence at most two of the five rows vanish on any nonzero full-support assignment. The distance is exactly three, by a singleton of degree three. Five is optimal even without the sparsity condition by the Singleton bound.

This is a literal triangle-holonomy gain in the readout budget: the odd-field example has no reference pins. It can be used as one local block in the [CRT probe design](slack_seminar_mixed_holonomy_sparse_linear_probe_budget_20261209.md). The field size matters because it supplies a third gain outside the paired signs.

### The ternary exception: six are necessary

Over \(\mathbb F_3\), five rows of distance 3 would need at least nine total variable incidences, so at most one singleton. With no singleton the edge multiplicities on the three pairs must be \(2,2,1\), up to permutation, by the three degree bounds. Any repeated gain within a doubled pair permits three zero rows by satisfying that pair and an adjacent edge. If both doubled pairs have distinct gains, they each use all nonzero field elements; one combination is compatible with the last edge, again giving three zero rows on full support.

With one singleton at vertex 1, the pair multiplicities are necessarily \(1,1,2\), with the doubled pair between vertices 2 and 3. Its gains must be distinct or the support \(\{2,3\}\) gives distance at most two. But on full support, satisfying the two single edges fixes the ratio of coordinates 2 and 3, which is one of the two gains on the doubled pair. Thus three rows vanish again. The six edges of \(K_4\) with one grounded vertex give distance 3 over \(\mathbb F_3\) just as over \(\mathbb F_2\): any nonconstant assignment has at least three edges between distinct value classes. The complete minimum for this parameter pair is therefore 6 at \(p=2,3\) and 5 at \(p\ge5\).
