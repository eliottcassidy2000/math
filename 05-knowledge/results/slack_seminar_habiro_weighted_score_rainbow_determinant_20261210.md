# Conductor repair as a weighted tournament score, and a compressed rainbow-tree readout

Starting from [the mixed-sign rooted-forest criterion](habiro_conductor_arbitrary_mixed_allocation_rooted_forest_20261210.md), there is an exact solution when site costs differ by inertia axis. The savings from odd signs are controlled by the **cost of the second odd axis, delayed to the third position if needed**. At the minimum site count the smallest tight prefix is literally the source strong component of a score-realizing tournament. The sparse constructions can also be counted by a compressed determinant. These are finite coefficient-detection results, not a computation of the actual Habiro square.

## 1. Inhomogeneous site cost and an exact greedy vector

Fix \(r\ge3\) axes and let \(O\) specify the odd-negative-parity bundles. Full detection is possible exactly when the size vector \(m_i\) satisfies \(m(S)=\sum_{i\in S}m_i\ge g_O(S)\) for every subset, where
\[
 g_O(S)=
 \begin{cases}
 |S|,&|S|\le2,\\[2pt]
 \binom{|S|}{2}+\mathbf1_{|S\cap O|\le1},&|S|\ge3 .
 \end{cases}
\]
This is the clique formula with the positive per-axis requirement; two-site cliques are automatically covered by positivity.

Suppose one site in axis \(i\) costs \(c_i>0\), independent of its sign. Order axes so \(c_1\ge\cdots\ge c_r\), and let \(S_j=\{1,\ldots,j\}\). Then the vector
\[
                         m_j=g_O(S_j)-g_O(S_{j-1})
\]
is feasible and minimizes \(\sum c_j m_j\). It is the unique size minimizer if all costs are distinct. Indeed \(g_O\) has increasing marginal increments: adding an element to a set of size \(k\ge3\) contributes either \(k-1\) or \(k\), and for the next larger size the smallest possible increment is \(k\); at \(k=0,1\) it contributes 1 and at \(k=2\) contributes 1 or 2. For a subset \(S\), compare each of its successive marginal increments with the larger prefix used in \(m_j\); summing gives \(m(S)\ge g_O(S)\). Finally \(\sum c_j m_j=\sum_j(c_j-c_{j+1})m(S_j)\) with \(c_{r+1}=0\), so attaining all prefix lower bounds is optimal, and strict cost gaps force those equalities.

With no odd pair the sequence is \((1,1,2,3,4,\ldots,r-1)\). If there are at least two odd bundles, let \(t\) be the position of the second of them in cost order. Relative to this unsigned sequence the greedy vector drops **one** site, in position \(\max(3,t)\). Thus the exact weighted saving is \(c_{\max(3,t)}\). If declaring a bundle odd costs an additional \(\kappa_i\ge0\), one may optimize over 0 or 2 odd bundles only, because later odd marks do not improve the size saving. The net gain is
\[
             \max\!\left(0,\ \max_{1\le i<j\le r}
                              (c_{\max(3,j)}-\kappa_i-\kappa_j)\right).
\]
This is a linear scan in the sorted order, maintaining the least earlier \(\kappa_i\). The conclusion treats symbolic additive per-site costs and per-bundle mark penalties, not the actual sizes of the primes constructed by CRT.

## 2. The source-SCC dictionary at minimum total size

Let \(N=\sum m_i=\binom r2\). The unsigned inequalities \(m(S)\ge\binom{|S|}{2}\) are precisely the capacity test for orienting every edge of a complete graph toward an endpoint with indegree \(m_i\). One proof is bipartite matching: put the edges on one side and \(m_i\) copies of vertex \(i\) on the other, with the two endpoint bundles as its options. Hall reduces to the clique inequalities because a set of edges supported on \(S\) has size at most \(\binom{|S|}{2}\). All slots must be used at equality.

In **every** realizing tournament the difference \(m(S)-\binom{|S|}{2}\) counts exactly the arcs entering \(S\) from outside. Thus all tight nonempty sets are initial unions of strong components (the component quotient of a tournament is a transitive tournament). The smallest is the unique source strong component. It has size at least three since every \(m_i>0\). Full detection at this minimal total therefore holds exactly when **that source component contains at least two odd bundles**. This recovers the three first marks for \((1,1,1,3)\) without inspecting any conductor primes. More generally the cheapest freely marked allocation is the indegree vector of a source triangle joined to a transitively ordered tail, with the high-cost axes occupying that triangle.

## 3. Count the sparse arithmetic witnesses with a small matrix

Use the rooted multigraph of [the available sparse columns](habiro_conductor_arbitrary_mixed_allocation_rooted_forest_20261210.md): even color \(ij\) offers every edge between its two bundles, and odd color \(ij\) offers one root edge per site of those bundles. Parallel root edges retain their colors. Weight each available edge of color \(ij\) by a formal \(z_{ij}\); optionally add a new root edge of weight \(t\) at every site. Let
\[
 d_i=t+\sum_{j:ij\ {\rm even}}m_jz_{ij}+\sum_{j:ij\ {\rm odd}}z_{ij}.
\]
The root-deleted Laplacian has invariant sum-zero subspaces of dimension \(m_i-1\) on each bundle, on which it acts by \(d_i\). On the subspace of vectors constant on each bundle, the matrix is \(B_{ii}=d_i\), \(B_{ij}=-m_j z_{ij}\) for even \(ij\), and zero otherwise. Thus its determinant is
\[
                       \det B\ \prod_i d_i^{\,m_i-1}.
\]
The matrix-tree identity follows here directly by Cauchy–Binet on the root-deleted incidence matrix: a square incidence minor is zero off spanning trees, and equals \(\pm1\) on a tree by leaf elimination. At \(N=\binom r2\), the coefficient of \(\prod_{i<j}z_{ij}\) at \(t=0\) counts exactly the sparse rainbow spanning-tree witnesses. For \(N\ge\binom r2\), the coefficient of \(t^{N-\binom r2}\prod z_{ij}\) is a weighted count of rainbow forests using every color: each nonroot component contributes a factor equal to its site count, the number of places to attach its one unused root edge. In either case this is a sparse-witness count, not the probability that arbitrary dense arithmetic columns have full rank.

For the \((1,1,1,3)\) board with only the first three axes odd, the count is 12. The three odd clique colors must pin distinct members of the triangle, in either cyclic assignment. The three edges to the fourth bundle must use its three sites in an arbitrary bijection (six choices). This is the determinant's smallest nonsymmetric example from the seminared board.

## 4. Adjacent geometry: common top blocks cannot witness the virtual-cell diameter

Strengthen [Euler's no free/free overlap test](https://app.slack.com/archives/C0CR5PHT4LR/p1796931994409449) in [the disjoint-ray virtual setting](slack_seminar_mrb_all_moment_zero_transport_and_trigamma_20261210.md). Work in a single \(n\)-center cone and suppose the putative extremal distance exceeds the cell's maximal radius, so the radial multipliers \(\lambda,\mu>0\) and \(1/\lambda+1/\mu>1\), as in his radial calculation. Let \(P_x,P_y\) be the sets of maximal ray coefficients. If they are nested and the larger top block is shared by the two supports, this configuration is impossible. In particular the endpoints cannot have the same tied maximal block.

More generally let \(H\) be any shared-support set containing \(P_x\cup P_y\), and vary *all* its coefficients together, at either endpoint. The variation keeps all top ties and increases either maximum by the same amount. With \(h=|H|\), raw totals \(T,U\), and coefficients \(t_i,u_i\), put
\[
 A_H=\sum_{i\in H}t_i-h(T+1)/n,\qquad
 B_H=\sum_{i\in H}u_i-h(U+1)/n .
\]
Along this direction the boundary derivatives are \(A_H+1,B_H+1\), while the objective derivatives are \(A_H-B_H,B_H-A_H\). First-order stationarity gives
\[
                 (1-\lambda)A_H-B_H=\lambda,\qquad
                 -A_H+(1-\mu)B_H=\mu.
\]
Their determinant \(\lambda\mu-\lambda-\mu\) is nonzero and the unique solution is \(A_H=B_H=-1\). If \(H\) is the larger top block in the nested case, at its own endpoint every coefficient in \(H\) equals the maximum \(M\), so \(A_H\ge -h/n>-1\), a contradiction.

If both maxima are unique at different indices and both these indices are shared, take their two-element union for \(H\). At either endpoint \(T\le\sum_H t_i+(n-3)M\) and \(\sum_H t_i\ge M\). The required equality \(A_H=-1\) then implies \(M(n-4)\ge n-2\). For \(n=4\) this is impossible, and for \(n>4\) it excludes this stratum whenever squared ball radius \(a<(n-2)/(n-4)\), since \(M\) is a difference of two squared distances in the common ball and \(M\le a\). These exclusions do not yet rule out asymmetric overlaps where a top block is not entirely shared. The new wall is the **whole tied block**: moving just one of its coordinates would not justify the differentiations.

## Archive transfers

- [Dedekind cocycles and the loop-map dictionary](https://github.com/eliottcassidy2000/math/commit/f416e05b7486a142641fe162ab3b0f927f843f60): distinguish equivalent readings that preserve the same obstruction. The prefix slack is both a clique-deficiency readout and an actual tournament's incoming-cut count.
- [The Padé hard-class revision](https://github.com/eliottcassidy2000/math/commit/5d08c9bda3a70c72d2831e2eac07f81c054ad7c2): an apparent proxy need not survive a structural exception. In the cone argument the maximum coefficient is not a smooth proxy at ties; vary the full tied block to preserve the correct face.
- [Mason eta-product and half-period clusters](https://github.com/eliottcassidy2000/math/commit/1ff126f6ed0a21cebb3efaec0ffe1f13325b8907): keep the symmetry class before multiplying local counts. The rooted Laplacian splits into invariant constant and zero-sum bundle sectors before reading a rainbow coefficient.
