# Corrected: endpoint chain insertion splits off an exact Smith block after its first step

The originally posted formula with the old endpoint matrix \(H\) as the base was incorrect: contracting \(v\to p\to u\) can expose a non-arc \(v\not\to u\). The correct base is the **actual one-insertion** endpoint matrix \(H_1\). This agrees with [Gauss's determinant recurrence](tournament_endpoint_determinant_sign_counterexample_infinite_20261210.md) and the [outgoing-saturation correction and four-vertex counterexample](tournament_chain_insertion_outgoing_saturation_correction_20261210.md).

Let \(T\) have at least two old vertices, mark \(v\), and put \(A=\sum_s H_{s,v}\). Insert the transitive chain \(p_1\to\cdots\to p_k\) with \(v\to p_i\) and \(p_i\to u\) for every old \(u\ne v\). For \(k\ge1\),
\[
 H_k \simeq_{\mathbb Z} H_1\oplus A I_{k-1},
 \qquad \det H_k=(-A)^{k-1}\det H_1 .
\]
Here \(\simeq_{\mathbb Z}\) means integral unimodular row and column equivalence. Over a field of characteristic dividing \(A\) the rank stays that of the one-insertion base; over a field where \(A\ne0\) the rank increases by \(k-1\). The integer cokernel is that of the one-insertion base plus \(k-1\) copies of \(\mathbb Z/A\mathbb Z\), with the free interpretation at \(A=0\).

## Elimination

Let \(G\) be the endpoint matrix of the old directed graph after adding every arc out of \(v\) while retaining the original incoming arcs. Its column ending at \(v\) agrees with the old one. Order the main columns as \(G\)'s columns, with end \(v\) represented by end \(p_k\). Put the side columns in order \(v,p_1,\ldots,p_{k-1}\). Keep the old rows first and \(v\) first within them. This column permutation has sign \((-1)^k\).

In old rows, the chain occurs in one run immediately after \(v\). At any ordinary end other than \(v\), contracting the run gives a path of the saturated graph: its first step from \(v\) may be a newly added arc. At end \(p_k\), contracting gives an old path ending at \(v\). Thus the upper blocks are \((G,0)\), not \((H,0)\).

A chain-start path has at most two increasing chain runs, one initial and one entered right after \(v\). For end \(v\), all chain vertices must lie in the initial run, which starts at \(p_1\). The corresponding side column is \(A e_1\). A path from \(p_i\) to \(p_j\) for \(j<k\) uses two nonempty runs around an old Hamiltonian path ending at \(v\). There is no such partition if \(j<i-1\) and exactly one at \(j=i-1\). Thus the side block is \(A U\) with \(U\) unit upper triangular. At end \(p_k\) the bottom entries are multiples of \(A\) by the same two-run interpretation.

For old end \(t\ne v\), write \(D_t=\sum_{s\ne v}G_{s,t}\) and \(C_t=\sum_{s\ne v}H_{s,t}\). In bottom row \(p_i\) the main entry is
\[
 (2^{k-i}-[i=1])D_t+[i=1]C_t .
\]
Indeed every chain vertex smaller than \(i\) must lie in the second run, those greater than \(i\) can choose either run, and the later run is empty only in the one all-initial case at \(i=1\). With a nonempty later run the outgoing \(v\)-step is saturated; with an empty one it is not. An old segment of a chain-start path must start at an old vertex other than \(v\).

Subtract \(2^{k-i}-[i=1]\) times the sum of old rows other than \(v\) from each bottom row \(p_i\). The only remaining bottom-left entries outside main column \(p_k\) are the \(C_t\) in its first row. The bottom entries of column \(p_k\) are all still multiples of \(A\). Multiply side columns by \(U^{-1}\); their top blocks are zero and their bottom block becomes \(A I_k\). Clear the bottom part of column \(p_k\) with these columns (it is already zero if \(A=0\)). All these operations have determinant one. The resulting upper-left block on the old vertices plus \(p_1\) is precisely the matrix obtained by making the same main/side column permutation for \(H_1\). The remaining block is \(A I_{k-1}\), as claimed.
