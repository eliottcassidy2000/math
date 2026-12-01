# Prime-degree transport reduces the 14-branch defect design to 182 field entries

This strengthens the conditional [Paley defect-clique obstruction](../moore_57_offbranch_window_plane_obstruction_20261127/README.md). Suppose a Moore-perfect table has **14 branches** with exact converse interior transport on every edge of their clique. This is an assumption about the particular encoding, not a property proved for every degree-57 Moore graph.

## The 26-slot orbit becomes affine

As in the 15-branch proof, compare interior tournaments in a common reference branch. A closed walk of even length acts by an automorphism; a closed walk of odd length acts by an anti-automorphism. Its parity is well-defined on the induced permutation, and the even kernel has odd order (an involution cannot preserve a tournament arc whose endpoints it swaps). Signed row sums of the 56-slot tournament are nonzero, and odd transports reverse their signs. Each transport orbit therefore has two score-sign halves of equal odd size, each transitive under the even kernel. Between two distinct branches the 12 routes through other clique branches have distinct endpoints in the relevant half. Thus each half has at least 12, hence at least 13 sites and the halves have sizes 13 and 15.

In the 13-site half the even group is transitive and not doubly transitive (its order is odd). [Burnside's prime-degree theorem, in affine form](https://arxiv.org/abs/math/0310200), gives coordinates in \(\mathbb F_{13}\) in which every even transport is affine. Transport the reference point chart to **every** positive half by an even walk and to **every** negative half by an odd walk. Both choices of walk parity are possible in a clique. Each point-to-line matching is then affine: its map in these charts is an even closed transport in the reference branch.

Write the mapping from point group \(i\) to line group \(k\) as \(x\mapsto a_{ik}x+b_{ik}\) for \(i\ne k\). The two-step point-to-point maps through any two eligible line branches have the same slope. Otherwise their two affine graphs would intersect at one input, producing two routes from a point to the same point. Thus \(a_{ik}/a_{jk}\) is independent of \(k\ne i,j\). These ratios force \(a_{ik}=r_i c_k\) off diagonal: use the ratios with reference row 0 to define \(r_i\), take \(c_k=a_{0k}\) for \(k\ne0\), and compare two nonzero rows on a common other column to obtain \(c_0\). Rescale point and line group coordinates independently to make every slope 1.

We are left with just one hollow \(14\times14\) table \(B=(b_{ik})\) over \(\mathbb F_{13}\), 182 entries. For each pair of rows \(i,j\), all 12 differences \(b_{ik}-b_{jk}\) for \(k\notin\{i,j\}\) are distinct. The dual condition on columns is the same rectangle test. This is necessary, not sufficient for the entire Moore table.

## The missing-partner graph is connected and the incidence is nonsingular

Let \(r_i=\sum_{k\ne i} b_{ik}\) in \(\mathbb F_{13}\) (new notation for row sums), now with all slopes normalized. The unique missing partner in group \(j\) of point \(x\) in group \(i\) is at coordinate \(x+\delta_{ij}\), with
\[
 \delta_{ij}=-r_i+r_j+b_{ij}-b_{ji}.
\]
Indeed the sum of the 13 elements of the field is zero. The missing-partner graph \(A\) is a cyclic cover of \(K_{14}\): each edge translates a point coordinate by \(\delta_{ij}\). A closed walk with nonzero translation generates every translation in the prime field, making the graph connected. If there is no such walk, choose a potential \(t_i\) so that \(\delta_{ij}=t_j-t_i\); subtract it from coordinates to see exactly 13 copies of \(K_{14}\). In particular **no intermediate component size** is possible. Whether the cover is connected can now be decided by the sums of \(b_{ij}-b_{ji}\) on triangles through one fixed branch.

Let \(N\) be the \(182\times182\) point-line incidence matrix, \(D\) the block matrix of all ones within each group, and \(A'\) the dual missing-partner graph. We have \(NN^{\mathsf T}=13I+J-D-A\); the column identity is the same with \(A'\). On global constants the row Gram acts by 169, on group-constant global contrasts by 1, and on vectors summing to zero in each group by \(13I-A\). Hence its nullity is the number of connected components of \(A\) minus one. The same holds for \(A'\), and the two nullities must agree.

If the point cover splits, the dual therefore also splits into 13 cliques, each meeting all 14 old groups once. Add a new line group with one line for each point clique, and a new point group with one point for each dual clique. Incidences of a new line/point are its corresponding clique, with no incidence between the two new groups. Every old point meets exactly one old line in each dual clique: no two of its 13 lines can belong to the same missing-pair clique. The dual argument applies to old lines. The enlarged design has 15 groups per side, each with 13 sites, each line meeting the other 14 groups once, and every pair of points from different groups sharing exactly one line. The standard completion in the earlier note (one extra point and line per group, one point at infinity and one final line) would give a projective plane of order 14. [Bruck–Ryser](https://doi.org/10.4153/CJM-1949-009-2) forbids it. Therefore **both covers are connected and \(N\) is nonsingular**, if the hypothesized exact-converse 14-clique exists at all. In particular the skew differences \(b_{ij}-b_{ji}\) cannot be a gradient. They cannot be symmetric after independent gauge changes.

Fourier decomposition makes this a smaller determinant test. At the trivial character the incidence matrix is \(J_{14}-I_{14}\) with determinant \(-13\). For a primitive 13th root \(\zeta\), the other blocks are Galois conjugates of the hollow matrix \(M_\zeta\) with entries \(\zeta^{b_{ij}}\). Therefore
\[
 \det N=-13\operatorname{Norm}_{\mathbb Q(\zeta)/\mathbb Q}(\det M_\zeta)\ne0,
\]
and \(13^2\mid\det N\), since \(M_\zeta\) reduces to \(J-I\) modulo \(\zeta-1\). In fact \(v_{13}(\det N)=2\) exactly when \(\sum b_{ij}\not\equiv0\bmod 13\). Expanding about \(\zeta=1\), the constant is \(-13\) (order 12 at \(\zeta-1\)); the coefficient of the linear term is \(-\sum b_{ij}\), by \(\operatorname{adj}(J-I)=13I-J\). The norm has valuation equal to the \((\zeta-1)\)-valuation because this prime is totally ramified with norm 13.

Thus the 14-branch design is not forced to complete by this argument; rather, if it exists, **it must be in the connected, non-flat case**. The reduction rules out a symmetric translation ledger and specifies a more economical search. It does not narrow the numerical off-branch window without additional constraints on the remaining Moore transports.


### Small controls: the non-flat case is real

The same hollow-table test makes sense over every odd prime \(p\), with \(p+1\) branch labels. Gauging row zero and column zero and the entry \((1,2)\) to zero fixes a spanning tree in the bipartite position graph. The replay enumerates every normalized labelled table by rejecting any completed off-diagonal rectangle whose alternating sum vanishes. Over \(\mathbb F_3\) there are 22, of which 2 are flat and 20 connected. Over \(\mathbb F_5\) there are 960, **all connected**. Thus collision-free affine transport does not force missing cliques, even at a prime directly below the order-6 projective-plane obstruction. These controls are partial incidence designs only; neither proves the existence of a valid table at 13 or its extension to a Moore encoding.


### A circulant \(14\)-branch table is impossible

An especially short ansatz takes \(b_{ij}=f(j-i\bmod14)\) in one cyclic order of the branches. It needs only 13 residues as unknowns. For each \(1\le d\le7\), the \(12\) differences \(f(k)-f(k-d)\), with \(k\notin\{0,d\}\), must be distinct. Larger \(d\) impose the same constraints with the signs reversed. Each collision is a homogeneous linear equation to avoid in the 13 residues.

The exact replay fixes \(f(1)=0\) by translation and normalizes the first later nonzero value to 1 by multiplication (the all-zero map cannot work). At each step it forbids a value if it would complete a violating equality; it checks all constraints on any completed assignment. Every normalization and branch is included. The search visits 270,840 nodes, below its 800,000 guard, and finds no table over \(\mathbb F_{13}\). Analogous searches find tables over \(\mathbb F_3,\mathbb F_5\) and rule out the circulant restriction over \(\mathbb F_7\). This rules out a literally circulant table in the **branch labels** after the affine slope normalization; it does not rule out general hollow tables, nor the distinct cyclic shift symmetry of the **slot labels** established by affine reduction. Run `node affine-circulant-replay.js`.
