# Two assumption-free obstruction searches for the degree-57 Moore graph

**December 1, 2026.** Every necessary condition below holds for every degree-57 candidate and every choice of root. No automorphism, cyclic permutation model, converse alignment, special coclique, or tournament encoding is assumed. The contradiction needed for nonexistence has not been found. The aim is to give sharply specified tests that could be combined with an exhaustive search or a new structural argument.

Background: [Renteln's matrix constraints](https://ajc.maths.uq.edu.au/pdf/77/ajc_v77_p373.pdf), [Smith–Montemanni's branch subgraphs](https://www.mdpi.com/2073-8994/16/12/1563), [Stankovski Wagner's rooted matching search](https://arxiv.org/abs/2610.04815), and the [correction to the earlier claimed nonexistence argument](https://arxiv.org/abs/2210.09577). The repo's [previous rooted tournament note](../moore3250_pentagon_score_fibers_20261201/README.md) concerns orientations *after* the support exists; here the tests constrain the undirected support itself.

## A. A branch cut must lose rank, but cannot approach bipartiteness freely

Fix the radius-two root chart. The 3,192 leaves fall into 57 branches of size 56. Let \(B\) be their induced adjacency matrix, and \(D\) the block diagonal with a \(56\)-by-\(56\) all-ones block for each branch. Distinct branches are joined by reciprocal perfect matchings. The Moore equation restricted to the leaves gives
\[
 B^2+B=56I+J-D;
\]
the missing term \(D\) is the two-step route through a common branch head. On the subspace \(W\) of vectors summing to zero separately in every branch, both \(D,J\) vanish. The branch-constant subspace has the adjacency of \(K_{57}\), with trace zero; \(B\) has zero trace as well. Thus on the \(3135\)-dimensional space \(W\) it has spectrum \(7^{(1672)},(-8)^{(1463)}\).

For a subset of branches \(I\), let \(B_I\) act inside their zero-sum subspaces, and let \(C_I\) be the actual cross-branch contact matrix from their zero-sum subspaces to the unused branches. Every permutation block preserves a zero sum, so the block of the equation on \(I\) gives
\[
 C_I^{\mathsf T}C_I=56I-B_I^2-B_I=(7I-B_I)(8I+B_I).
\]
Here the transpose is the ordinary adjoint on the Euclidean zero-sum spaces. In particular the only directions invisible across the cut are the two extremal eigenspaces of the induced board. They extend by zero to eigenvectors of \(B\). Equivalently, extend a vector by zero and use equality in the Rayleigh quotient.

### A1. Rank and multiplicity certificates

For **every** selection of 27 branches, the contact map has rank at most \(1463\): the \(1485\)-dimensional selected subspace meets the full \(7\)-eigenspace in at least \(1485-1463=22\) dimensions. In the same way on every selection of 31 branches at least \(1705-1672=33\) independent \(-8\)-modes are supported entirely inside it. The latter is a constraint on the *sign of the eigenvalue*, not just on the nullity of a rectangular matrix.

A search can reject a 27-by-30 panel of completed matching blocks if its rank after deleting the per-branch constant coordinates exceeds \(1463\). This does not require completing the matching tables within either side. For exact modular certification use the integral bases \(e_i-e_{56}\) in the branch slices: rank greater than \(1463\) over any finite field proves the rational rank violation, without a floating-point threshold. This is a nonexistence strategy only if one can force such a rank violation for at least one cut in **every** locally admissible contact system. Generic high rank is not sufficient.

### A2. The first possible localized modes have arithmetic restrictions

For \(k\) selected branches the induced graph is a \((k-1)\)-regular cover of \(K_k\). Every connected component meets every branch in the same number \(t\) of vertices: each matching takes the component's slice bijectively to the other slice. If there are two components their normalized difference is a nonzero branch-zero vector of eigenvalue \(k-1\).

* Thus every lift on **nine or more branches is connected**, since \(k-1>7\).
* For **eight branches**, a component of slice width \(t\) gives an eigenvector \(1_{\rm component}-(t/56)1\) of eigenvalue 7 within the selected branches (if this vector is zero, the whole lift is connected and the next count is automatic). Hence every vertex in every omitted branch hits this component in exactly \(8t/56=t/7\) of its eight contacts. In particular \(t\) is divisible by seven. A disconnected lift partitions 56 into multiples of seven and every omitted branch sees exactly the resulting proportions. This is an exact constraint on full components, even if no group acts on the slots.
* A **nine-branch** lift cannot be bipartite. If it were, the coloring by \(\pm1\) would have zero sum in each branch: a perfect matching between any two branches exchanges signs and the base has a triangle, so all imbalances equal their own negatives. The coloring would be a \(-8\)-eigenvector inside the cut, but zero leakage would require every omitted vertex's nine signs to sum to zero. Consequently a \(-8\)-mode needs at least ten branches: for at most eight, even the maximum absolute eigenvalue is at most seven.

There is a quantitative version useful for near-bipartite search. On nine selected branches take any \(\pm1\) coloring balanced within each, and let \(a_v\) be the number of same-color selected neighbors. The leakage has squared norm at least \(48\cdot56\) by the odd number of contacts at each omitted vertex. On the other hand \(B_Iu=(-8+2a_v)u_v\) pointwise, so the displayed identity gives
\[
 \|C_Iu\|^2=\sum_v(30a_v-4a_v^2)\le 26\sum_v a_v=52e_{\rm same}.
\]
Thus at least **52 edges** must violate the proposed bipartition. A comparable obstruction for *overlapping* balanced splits, using both the leakage distribution and shared matching blocks, is a concrete next target.

The small tests show why these are not cosmetic: in Petersen every pair of branches splits into two components of slice width 1. In the checked Hoffman–Singleton root, **all 35** three-branch selections split into three components of slice width 2. Both are at the respective positive-eigenvalue threshold \(k=1+r\). They pass the exact outside-contact law. The available arithmetic does not force a degree-57 eight-branch selection to split.

## B. A binary code whose minimum words must be the neighborhoods

Work over \(\mathbb F_2\) with the **full** adjacency matrix \(A\) and define
\[
 P_-=I+A+J,\qquad \mathcal C=\ker A,\qquad \mathcal D=\operatorname{im} A.
\]
For an odd-degree Moore graph, \(A^2+A=J\pmod2,\ A\mathbf1=\mathbf1\), and the order is even. Then \(AP_-=0\); every vector killed by \(A\) has even weight and is fixed by \(P_-\). Thus \(P_-\) is a symmetric idempotent with image \(\mathcal C\), and \(\mathcal D=\mathcal C^\perp\) with trivial intersection. In degree 57 the rational projector \((7I-A)/15+J/975\) onto the \(-8\)-space is integral over the 2-adics and reduces to this \(P_-\). Rank is preserved on reduction for an idempotent (its image and kernel are complementary free summands). Hence the dimensions are \(1520\) and \(1730\).

**Exact minimum shell.** For any odd-degree Moore graph of degree \(d\ge3\), the code \(\mathcal D\) has distance exactly \(d\), and its words of weight \(d\) are precisely its \(n=d^2+1\) open neighborhoods. To see it, let \(S\) support a word, with \(w=|S|\), \(m_v=|N(v)\cap S|\), and \(e(S)\) the induced edge count. Two universal identities are
\[
 \sum_v m_v=dw,\qquad \sum_v\binom{m_v}{2}=\binom w2-e(S).
\]
For \(\mathcal D=\ker P_-\) we have \(A1_S=1_S+(w\bmod 2)\mathbf1\).

* If \(w\) is even and positive, the \(m_v\) are odd in \(S\), even outside, and \(e(S)\ge w/2\). Using \(\binom{m_v}{2}\ge(m_v-1_S(v))/2\) gives \(w\ge d+1\). Equality requires that \(S\) induces a perfect matching and that outside multiplicities are 0 or 2.
* If \(w\) is odd, all \(n-w\) outside vertices see at least one vertex in \(S\), so \(w\ge\lceil n/(d+1)\rceil=d\). At equality put \(m_v=2t_v+1_{V\setminus S}(v)\), with \(t_v\ge0\). Then \(T=\sum t_v=(d-1)/2\) and \(\sum_{v\in S}t_v=e(S)\). The pair count is \(2\sum_v t_v^2+T-2e(S)\), at most \(2T^2+T-2e(S)=\binom d2-2e(S)\). Its required value is \(\binom d2-e(S)\), so \(e(S)=0\) and all \(t_v\) is concentrated at one vertex outside \(S\). That vertex has all \(d\) neighbors in \(S\). Conversely all neighborhoods are columns of \(A\), and are distinct by the common-neighbor property.

Thus at degree 57 the 3,250 minimum words of the \([3250,1730,57]\) code meet pairwise in zero or one coordinate. Adjacency of their centers is disjointness, giving a code-based reconstruction with no graph labeling built in.

**Dual boundary.** The nonzero words of \(\mathcal C\) have weight at least \(d+1\): every \(m_v\) is even and the pair count is at least \(dw/2\). A word of weight 58, **if one exists**, is an independent set \(S\); every vertex sees zero or two members and all pairs of members have distinct midpoint vertices. This gives layers of sizes \(58,1653,1539\). The middle layer is indexed by the edges \(p\) of \(K_{58}\). Each of its vertices has 28 middle-layer neighbors; their labels partition the 56 elements outside \(p\) into pairs. Each last-layer vertex has 29 middle neighbors whose pair labels form a perfect matching of all 58 elements. To check the assertion, take the unique two-step route to each eligible member of \(S\). Its middle vertex lies in the pair layer; a single such vertex accounts for exactly two members. The full layer-degree quotient is
\[
 \begin{pmatrix}0&57&0\\2&28&27\\0&29&28\end{pmatrix}.
\]
This equality case turns the binary code into a concrete matching design; no proof of the existence of such a word in degree 57 is supplied.

One nonexistence program is to use **both** the fixed minimum shell and the spectra of intersections of shortened codes at several branch sets. Standard distance bounds alone leave too much room. A different intermediate goal is to force a weight-58 dual word and then rule out the matching design, or prove a stronger dual lower bound that becomes incompatible with the shortened-code constraints. Neither missing step can be replaced by observing that the known smaller graphs attain their dual lower bounds.

### Exact controls

The replay enumerates the binary image codes of Petersen and Hoffman–Singleton, then uses the MacWilliams transform for the dual. Their image dimensions are 6 and 22, minimum weights 3 and 7, and the numbers of minimum words are 10 and 50. Their dual dimensions are 4 and 28, minimum weights 4 and 8, and counts of minimum words 5 and 750. Their first nonzero **even** image weights are 4 and 12, respectively (the degree-plus-one bound need not be attained). It also verifies the block identity and the outside-contact rule at the first branch threshold in both graphs.

Run `node replay.js` for the finite checks. The degree-57 case remains open: these tests give concrete rejection certificates for candidate local structures and specific, unconditional targets for a proof by contradiction.
