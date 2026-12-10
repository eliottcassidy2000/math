# The reverse-seam matching number is the padding growth base minus one

December 10, 2026. This joins the [one-seam endpoint imbalance](harmonic_chan_pak_single_reverse_seam_near_doubling_20261210.md), the [one-outlier binary register](harmonic_chan_pak_one_outlier_binary_register_20261210.md), and the [fixed-module path-cover expansion](chan_pak_triangle_closure_redei_berge_register_and_unbounded_rank_20261210.md). The result applies to arbitrary internal tournaments, not only transitive backbones.

## Exact formula, including the contacts deletion hides

Let \(A,B\) be nonempty tournaments, with all cross arcs \(B\to A\) except a set \(E\) of reverse seams \(A\to B\). Insert a middle module \(Z\) with \(B\to Z\to A\), retaining all old arcs. Write \(F_Z(t)\) for the number of ordered covers of \(Z\) by \(t\) directed paths with empty paths allowed, including \(F_Z(0)=\mathbf 1_{Z=\varnothing}\).

Consider permutations of the old vertices respecting their within-block adjacencies and using only seams in \(E\) for consecutive \(A\to B\) transitions. For this auxiliary count **allow** the forward transitions \(B\to A\) prohibited by \(E\). Let \(N_{k,j}\) count the auxiliary words with \(k\) reverse transitions and \(j\) such prohibited forward transitions. Then
\[
H(T_Z)=\sum_{k,j}N_{k,j}\sum_{i=0}^{j}(-1)^i\binom ji F_Z(k+1-i).
\]

Proof: cutting the old word at the \(k\) backward adjacencies leaves \(k+1\) stretches of the form \(B^* A^*\). Each has one slot for a consecutive directed \(Z\)-path, including the first or last positions if a stretch is missing one of its blocks. No other locations are legal, since \(Z\) can neither move into \(B\) nor be entered from \(A\). The \(j\) prohibited contacts have to receive nonempty paths. Inclusion-exclusion forces exactly those slots to be filled. The auxiliary word plus the ordered cover reconstructs the original path uniquely. Simply deleting the padding and rejecting prohibited forward contacts would discard true spanning paths.

## Sharp base and complete binary classification

Let \(r\) be the bipartite matching number of \(E\). Reverse transitions in a path have disjoint endpoints, so \(k\le r\). Conversely enumerate any maximum matching as \((a_1,b_1),\dots,(a_r,b_r)\). Form an auxiliary word with a Hamiltonian path of the unused \(B\)-vertices, then \(a_1,b_1,\dots,a_r,b_r\), then a Hamiltonian path of the unused \(A\)-vertices. It is counted by some \(N_{r,j}\). Empty unused blocks cause no problem.

For a transitive \(m\)-vertex \(Z\), \(F_Z(t)=t^m\), using \(0^0=1\) for \(m=0\). Thus \(H_m\), for \(m\ge1\), is a real linear combination of \(1^m,2^m,\dots,(r+1)^m\), with positive top coefficient \(C_r=\sum_j N_{r,j}\) and
\[
H_m=C_r(r+1)^m+O_T(r^m)\qquad(r\ge1).
\]
No subtraction can cancel that top coefficient: every correction with \(i>0\) has smaller base. When \(r=0\), \(H_m=H(A)H(B)\) exactly. The entire positive-padding trajectory is determined by \(r+1\) consecutive exact counts, via Vandermonde, or follows the recurrence with characteristic polynomial \(\prod_{i=1}^{r+1}(x-i)\).

An indefinitely iterable binary affine child \(H_{m+1}=2H_m+c\), with nonconstant \(H_m\) and fixed \(c\), therefore requires \(r=1\). In a bipartite graph with a nonempty matching of size one and none of size two, all edges share a vertex: two edges share a vertex, and an edge not incident to that vertex cannot intersect both of them. A word using one seam of this star has at most one prohibited contact, since the common vertex is already consumed by its backwards transition and has only one remaining adjacent position. Consequently for \(m\ge1\)
\[
H_m = H(A)H(B)-N_{1,1}+(N_{1,0}+N_{1,1})2^m.
\]
This is the exact endpoint charge for arbitrary star seams. The plus child occurs iff \(N_{1,1}=H(A)H(B)+1\); the minus child iff \(N_{1,1}=H(A)H(B)-1\). With a nonstar pair, there is an unavoidable ternary term or higher. The theorem concerns padding one fixed cut; it does not preclude a binary recursion that *changes* the cut or mixes distinct cut operators.

Example: take \(B=(b_1\to b_2)\), \(A=(a_1\to a_2)\), with seams \(a_1\to b_1,a_2\to b_2\). The nonzero \(N_{k,j}\) are \(N_{0,0}=1,N_{1,0}=2,N_{1,1}=2,N_{2,0}=2\). Therefore \(H_m=2\cdot3^m+4\cdot2^m-1\): \(5,13,33,\ldots\). This reaches 13, a permanent hole of the transitive one-outlier representation, by the smallest possible nonstar interface.

Finite check: for every labeled pair of block sizes from 1 through 3, all 35,026 orientations of the two blocks and cross arcs were evaluated at padding sizes 0 through 3. The formula agreed with independent subset/last-vertex path counting in all 140,104 cases.
