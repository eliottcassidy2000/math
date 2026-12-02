# Harmonic cochains detect where a Moore matching board fails

The useful step in Chloe van der Vlugt's [illustrated abstract](https://what-social-construct.github.io/homotopical-encrypt/?v=4174bc1#abstract) and [Paper 1](https://what-social-construct.github.io/homotopical-encrypt/paper-1.pdf) is the distinction between a common cochain class and the actual harmonic projector in fixed observation coordinates. The paper's direct fresh-sign information-theoretic result is one-time-pad behavior; its variable-coupling threshold result is a separate worst-case decision problem. Neither claim is used as a hardness assumption here. This note extends the repo's [local coherence and branch-chart viewpoint](../moore_marked_child_51_and_least_growth_address_20261202/README.md) with two results: **a two-edge projector observation determines an actual branch triangle transport**, and **a nonzero route defect cannot be confined to eight or fewer branches**.

## Set-up

Root at a vertex of a hypothetical degree-\(d\), diameter-two Moore graph. Its \(d\) neighbors head \(d\) branches with \(q=d-1\) leaves each. Between every pair of leaf branches there must be a perfect matching, because a leaf can reach each other head by a unique two-step path. Conversely start with *any complete reciprocal matching board*: disjoint branch sets, one permutation matching per pair, inverse matchings on reversal. Attach root and heads in the usual way. The board is not assumed to be a Moore graph.

Use the zero-sum fibre \(V_i=\{x\in\mathbb R^q:\sum x_a=0\}\) at each branch. Write \(P_{ij}:V_j\to V_i\) for the orthogonal permutation map and \(B=(P_{ij})_{i\ne j}\), diagonal zero. Assign edge \((i,j)\) its stalk \(V_i\) with coboundary \(D_{ij}f=P_{ij}f_j-f_i\). Choose either orientation for each edge; reversing it is an orthogonal change of edge coordinates. This is a graph cochain complex, with no faces. Filling a branch triangle as though its transport were flat is not valid: a fixed point of its permutation is an actual triangle in the leaf graph, forbidden in a Moore board.

Directly, \(D^*D=qI-B\). The Moore equation on the zero-sum fibres becomes
\[
B^2+B=qI,\qquad D^*D=B^2.
\]
The converse holds. On the full fibres, each off-diagonal block of \(B^2+B\) has every row and column sum \(q\). If it vanishes on the zero-sum fibre, it must be \(J_q\): each ordered endpoint has one route, either an edge or a unique two-step path. The diagonal blocks already equal \(qI\). The root and heads then give exactly the other routes. For \(d=3,7,57\), the positive/negative roots of the quadratic are respectively \((1,-2),(2,-3),(7,-8)\); the shifted 0-Laplacian eigenvalues are \((1,4),(4,9),(49,64)\). These square pairs come from the exact operator identity, not just a similarity of spectra.

## Projection tomography using only neighboring cochain probes

For a Moore board the exact-cochain projector is
\[
E=D(D^*D)^{-1}D^*=q^{-2}D(dI+B)D^* .
\]
This uses \((qI-B)(dI+B)=q^2I\). The harmonic edge projector is \(H=I-E\). For a single edge the diagonal blocks are \(E_{ij,ij}=(2/q)I\) and \(H_{ij,ij}=(1-2/q)I\). No measurement confined to one edge distinguishes the branch transport. But orient both observed edges away from branch \(i\), retaining its coordinates for both. Then
\[
-q^2 H_{ij,ik}=(d-2)I+P_{ij}P_{jk}P_{ki}\qquad(j\ne k).
\]
Indeed the diagonal part of \(dI+B\) contributes \(dI\), the two incident cross terms contribute \(-I\) each, and the remaining term is the displayed route around the triangle. Hold \(i\) fixed and normalize the labels so that \(P_{ij}=I\) for each other branch. The two-edge off-diagonal blocks now recover **every** remaining matching. Even their restrictions to the zero-sum space suffice, as every permutation fixes the constant vector. This is tomography on the ideal projector for a Moore chart, not a means of bypassing the work of obtaining that projector for an unknown chart.

The audit constructs Petersen and Hoffman–Singleton from explicit small graphs. In Hoffman–Singleton, the measured triangle holonomy on the first pair of spokes is \((0\ 1)(2\ 5)(3\ 4)\). Give the first two coordinates the probe \(b=e_0-e_1\) on each edge. Reordering sheets 1 and 2 at the measuring branch is a cochain isomorphism. Keeping the observed coordinate probes fixed, their harmonic cross inner product changes from \(-8/36\) to \(-10/36\), while the single-edge harmonic energies and cochain dimensions are identical. This is a physical-label distinction, not a claim that the gauge-reordered graphs are nonisomorphic. It explains precisely what is hidden by keeping only equal scalar measurements, as in the metagraph work.

## Route defects cannot stay on a small set of branches

Define on augmented fibres
\[
R=B^2+B-qI.
\]
It commutes with \(B\), is symmetric, and has zero diagonal blocks. The same residual on full fibres is obtained by subtracting the all-ones matrix from each off-diagonal block, and is zero on block constants. Thus the two representations give the same Frobenius norm. If \(m_{uv}\) counts elementary routes (direct or two-step) between leaves at different branches, then
\[
\|R\|_F^2=\sum_{u,v}(m_{uv}-1)^2=12\,t+8\,s ,
\]
where \(t,s\) count unoriented triangles and squares in the leaf graph. The sum uses ordered endpoints. The row sums of \(m_{uv}-1\) vanish blockwise, so the squares sum to \(\sum m_{uv}(m_{uv}-1)\). A triangle contributes an ordered direct/two-step pair in two orders for each of six ordered endpoint choices; a square contributes two two-step routes in two orders for each of its four ordered opposite endpoint choices. Distinct length-two routes never end in the same branch as their start, unless they return to their start, because each interbranch block is a matching.

Join branches \(i,j\) in the *defect graph* if \(R_{ij}\ne0\). For any of its nontrivial components \(S\), the principal residual \(R_S\) is nonzero, symmetric and trace zero, hence has a positive eigenvalue. Compress the equation \([B,R]=0\) to \(S\); since \(R\) has no blocks crossing from \(S\) to its complement, \(R_S\) commutes with \(B_{S,S}\). Take an eigenvector in the positive eigenspace of \(R_S\) that is also a \(B_{S,S}\)-eigenvector, then extend it by zero. It remains an \(R\)-eigenvector. The same commutation gives \(B_{S^c,S}R_S=0\), so the extended vector is a full \(B\)-eigenvector of eigenvalue \(\lambda\). If \(k=|S|\), the operator norm of \(B_{S,S}\) is at most \(k-1\), by Cauchy–Schwarz or block row sums of isometries. The positive eigenvalue is \(\lambda^2+\lambda-q>0\), so \(k(k-1)>q\).

At \(d=57\), \(q=56=8\cdot7\). **Every nontrivial defect component touches at least nine branches.** There is a more flexible form: the subgraph induced by the actual active leaf sites in a defect component must have spectral radius greater than 7 (use the same proof at individual site coordinates, where the full residual commutes with \(B\); to keep the full-fibre equation use also that a nonzero eigenvector is zero-sum in each branch). This yields an exact finishing test: if a fully reciprocal degree-57 board has all measured failures within at most eight branches, it is already a Moore board. It is not a claim that a partially filled projective chart can be extended to such a board.

If there is a clean branch \(k\), gauge \(P_{ki}=I\) there. Then \((BR)_{ki}=(RB)_{ki}=0\) says the blocks in each column of \(R\) sum to zero. In particular there are no defect vertices of degree one. Each nonzero block is a zero-row-and-column-sum integer matrix and has squared norm at least four. If no branch is clean there are at least 29 defect pairs. Otherwise there are at least nine pairs, and exactly nine forces the defect graph to be a single 9-cycle (the component size bound and minimum degree two). On that odd cycle consecutive oriented blocks are negatives of one another's transposes, so they must all equal the same skew-symmetric matrix. Its row sums vanish. It must contain a nonzero circulation, hence at least six nonzero entries: the underlying support has minimum nonzero degree two and contains a cycle. Therefore a nonzero residual has energy at least \(9\cdot2\cdot6=108\) in the 9-cycle case and at least 80 otherwise. Thus \(12t+8s\ge80\) for every non-Moore full degree-57 reciprocal board. This is a necessary bound, not an attainment claim.

## Practical use

A search should preserve full permutation matchings before applying the certification test. Compute the per-branch-pair blocks \(R_{ij}\) and separate genuine endpoint collisions from marginal row counts. If an apparent near-completion reports a few disconnected bad branch blocks each using at most eight branches, either it is already complete, or the checker has missed defects or failed reciprocity. A marked child of degree 57 in an incomplete girth-five graph is outside this theorem's domain. The result does not change the current 51-or-52 bound for the frozen projective seed.

Run **node audit.js**. A one-transposition perturbation of one physical matching is checked for both small graphs: Petersen produces two triangles and no squares (energy 24), Hoffman–Singleton two triangles and eight squares (energy 88). The audit checks these from actual leaf endpoints, along with the harmonic projector's off-diagonal formula on both graphs and the concrete gauge ambiguity.
