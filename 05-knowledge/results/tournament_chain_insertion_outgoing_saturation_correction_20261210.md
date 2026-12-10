# Chain insertion factors through the outgoing-saturated seed

The contraction step in the proposed [integral chain insertion theorem](tournament_endpoint_chain_insertion_smith_block_theorem_20261210.md) has to retain one more comparison. A new path segment \(v\to p\to u\) is always permitted, even if \(u\to v\) in the original tournament. On contraction, **add the arc \(v\to u\) but keep \(u\to v\) as well**. With this outgoing saturation the determinant factorization is exact for arbitrary seeds, and the [nine-vertex negative-sign seed](tournament_endpoint_determinant_sign_counterexample_infinite_20261210.md) still propagates unchanged.

Let \(H\) be the endpoint matrix of a seed with at least two vertices, mark \(v\), and set \(A=\sum_s H_{s,v}\). Let \(\widehat H\) be the endpoint matrix of the directed graph obtained by adding all missing outgoing arcs from \(v\), without removing any arcs. Insert \(p_1\to\cdots\to p_k\), with \(v\to p_i\) and \(p_i\to u\) for all old \(u\ne v\). Then for **\(k\ge1\)**,
\[
 \boxed{\det H_k=(-A)^k\det\widehat H.}
\]
For a strong seed, \(A>0\) and the new rational nullity equals the nullity of \(\widehat H\), not necessarily that of \(H\).

## Proof and integral version

Order rows as the original rows followed by the chain. In the main columns replace \(v\)'s slot by \(p_k\); put \(v,p_1,\ldots,p_{k-1}\) in the remaining side columns. The column permutation has sign \((-1)^k\). A path starting outside the chain must visit the whole chain in one increasing run immediately after \(v\). Contracting this run, the next old vertex if any is unrestricted, giving \(\widehat H\) in the upper-left block; for end \(p_k\) the contracted path ends at \(v\) and the saturated and original endpoint counts agree. The upper-right block is zero.

The lower-right side block is \(A U\) with \(U\) unit upper triangular: for the side end \(v\) all chain vertices occur initially and only start \(p_1\) is possible; for side end \(p_j\) (\(j<k\)) there are two runs, one starting \(p_i\) and one ending \(p_j\), with an old path ending at \(v\) between. No partition is possible when \(j<i-1\), and exactly one partition is possible at \(j=i-1\). This proves the determinant claim already.

One can retain the integral information too. Put \(b_t=\sum_{s\ne v}(H_{s,t}-\widehat H_{s,t})\) for old ends \(t\ne v\), and \(b_v=0\). In a bottom row starting \(p_i\) and ending at an old \(t\ne v\), there are \(2^{k-i}\) choices distributing later chain vertices between the initial run and a possible second run. If the second run is nonempty, the old path uses the saturated outgoing comparison at \(v\); if empty (possible only at \(i=1\), in exactly one way), the old path instead uses the unsaturated comparison. In either case the old path starts outside \(v\). Thus subtracting \(2^{k-i}\) times the sum of the main old rows other than \(v\) leaves precisely \(b_t\) in bottom row \(p_1\), and zero in the other rows, for these columns. For the main column \(p_k\) all bottom entries are multiples of \(A\) (contract to an old path ending at \(v\)). Apply \(U^{-1}\) to the side columns, then clear that main column's bottom entries. Over the integers the resulting block matrix is
\[
 \begin{pmatrix}\widehat H&0\\ e_1 b^T&A I_k\end{pmatrix}.
\]
If \(A=0\) the indicated multiples were already zero. For \(A\ne0\) this gives the rational block splitting, and over the integers the displayed extra row is the precise comparison that must not be discarded.

## Minimal small counterexample to the unsaturated claim

Take the strong four-vertex seed whose out-neighbor bitmasks are \((2,8,3,5)\), with vertices \(0,1,2,3\) and \(v=0\). It has \(A=2,\det H=-1\). Its saturated seed has \(\det\widehat H=-4\). The new tournament for \(k=1\) has out-neighbor masks \((18,8,3,5,14)\) and endpoint matrix
\[
 \begin{pmatrix}
 0&1&1&1&0\\0&0&1&0&1\\0&0&0&1&1\\0&2&0&0&0\\2&1&0&1&0
 \end{pmatrix},
\]
whose determinant is \(8\), not \(2\). All entries can be counted by scanning the \(5!\) possible listings.

For the [nine-vertex counterexample](tournament_endpoint_determinant_sign_counterexample_infinite_20261210.md), saturation at \(v=0\) adds just \(0\to2\). Exact subset path DP and integer determinants give \(\det H=\det\widehat H=-919800\) and \(A=10\). Hence its infinite negative-sign family remains correct, by the saturated recurrence, regardless of the failure of the unsaturated generalization.
