# Degree 57 versus planar unit distances

The [degree-57 existence problem](https://arxiv.org/abs/2610.04815) is abstract. Erdős's distinct question about the number of planar unit distances has a [2026 disproof of the proposed \(n^{1+o(1)}\) bound](https://cdn.openai.com/pdf/74c24085-19b0-4534-9c90-465b8e29ad73/unit-distance-proof.pdf), independent of the Moore graph. The Hadwiger–Nelson coloring question is separate from both. For the simple nonembedding argument only the classical seven-color upper bound is used, regardless of further lower-bound progress.

## A hypothetical Moore graph does not embed, even noninjectively

Let \(A\) be the adjacency matrix. The radius-two equalities give \(n=3250,\ d=57,\ A^2+A=56I+J\). On the orthogonal complement of the constants the two eigenvalues are \(7,-8\), of multiplicities 1729 and 1520 by the trace and dimension equations. This is the same spectrum used in the [earlier 7–8 clock calculation](https://github.com/eliottcassidy2000/math/commit/2302ef8a3849fcdb81fd95a9c844ad56bc7221fc).

For any vertex set \(S\), writing \(f=1_S\) and splitting into constants and zero-sum vectors gives
\[
2e_G(S)=f^TAf\ge65|S|^2/3250-8|S|.
\]
In particular \(\alpha(G)\le400\), so \(\chi(G)\ge9\), and a planar unit-distance representation assigning length one to every edge is impossible. This remains true if nonadjacent vertices may coincide: the pulled-back plane coloring would still be proper. Requiring nonedges to avoid unit distances is not necessary for the obstruction. The bound supplies no proof of nonexistence of the abstract graph.

## Quantitative consequence of translated distance-avoiding sets

Use any periodic distance-one-avoiding planar set of density \(\rho\). Randomly translate it by its lattice fundamental cell. Each fixed point is captured with probability \(\rho\). [Croft's explicit periodic construction, as described and quantified by Keleti, Matolcsi, de Oliveira Filho and Ruzsa](https://arxiv.org/pdf/1501.00168#page=2), gives \(\rho\ge0.22936\). An elementary alternative uses open radius-\(1/2\) disks centered at a triangular lattice of spacing 2, giving \(\rho=\pi/(8\sqrt3)\).

1. If a subset \(U\subseteq V(G)\) is represented with **all edges of the induced subgraph** at unit length, every captured vertex set in \(U\) is independent in \(G\). Thus \(\rho|U|\le400\), hence \(|U|\le1743\) with Croft (1764 with disks). This is a bound on vertex deletion only; it is not a bound on individually realizable edges.
2. In any assignment of points to all vertices, let \(B\) be the number of candidate edges that fail to have length one. In a random capture \(S\), every edge within \(S\) is among those \(B\) bad edges; each particular bad edge is captured jointly with probability at most \(\rho\). By the spectral inequality and Jensen,
\[
\rho B\ \ge\ \mathbb E e_G(S)\ \ge\ \tfrac{3250}2(65\rho^2-8\rho).
\]
Thus \(B\ge11227\) using Croft (10948 with disks). Out of the \(92625\) hypothetical edges, at most \(81398\) could be represented at unit distance by any single planar point assignment. This does not bound how many additional nonedges could become unit distances.

## A near-Moore exclusion independent of the open case

Suppose a planar unit-distance graph contains a **57-regular graph of girth at least five** on \(N=3250+e\) vertices, with all its graph edges realized. Radius-two balls have size 3250, so \(e\ge0\). Let \(R\) record pairs of graph distance greater than two, including different components if necessary. Then
\[
A^2+A=56I+J-R,\qquad R\mathbf1=e\mathbf1.
\]
The regular symmetric \(R\) commutes with \(A\); on a zero-sum eigenvector of \(A\) of eigenvalue \(\lambda\), it has eigenvalue \(56-\lambda^2-\lambda\) of absolute value at most \(e\). It follows that the least eigenvalue is at least \(-s_e\) with
\[
s_e=(1+\sqrt{225+4e})/2 .
\]
Applying the same spectral independent-set argument gives \(\alpha/N\le s_e/(57+s_e)\), while periodic planar capture gives \(\alpha/N\ge\rho\). Therefore \(s_e\ge 57\rho/(1-\rho)\). For \(\rho=0.22936\) this implies \(e\ge214.8296\ldots\). Since a 57-regular graph has even order, **\(N\ge3466\)**. The elementary disk version gives \(N\ge3458\). The necessary excess of at least 216 is a statement about planar geometric realizations even if the abstract Moore question never resolves. It is not a construction at the bound.

## Euclidean realizations that do see the 7–8 seam

On the abstract conditional graph, the orthogonal projectors onto the \(7\) and \(-8\) eigenspaces are
\[
P_7=(A+8I-(65/3250)J)/15,\qquad
P_{-8}=(7I-A+(50/3250)J)/15 .
\]
Taking their Gram vectors and scaling each so the edge distance is one gives nonedge distances \(\sqrt{8/7}\) in dimension 1729, and \(\sqrt{7/8}\) in dimension 1520, respectively. Among faithful *two-distance* realizations with all nonedges sharing one distinct distance, 1520 is minimal: the centered Gram matrix is in the algebra spanned by \(I,A,J\), is scalar on both nonprincipal eigenspaces, and cannot vanish on both. If nonedges must be farther than edges, the scalar on the \(7\)-space is larger, hence that space alone is the minimum rank 1729. These are not lower bounds for arbitrary higher-dimensional edge-only embeddings.

If the abstract degree-57 graph is ruled out, the diameter-two Moore list closes at \(2,3,7\) (nontrivial degrees), and abstract 57-regular girth-five-or-higher graphs, if any, need at least 3252 vertices just by the radius-two bound and parity. Our planar lower bound is already 3466 regardless. Conversely, existence supplies an abstract high-chromatic obstruction and the higher-dimensional realizations, not a planar unit-distance construction or progress on the now-refuted Erdős count conjecture.
