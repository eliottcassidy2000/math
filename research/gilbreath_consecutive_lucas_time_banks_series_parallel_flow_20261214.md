# Every consecutive Lucas time bank is a series-parallel flow problem

The [meet-bank theorem](https://github.com/eliottcassidy2000/math/commit/6432c85b2af8cd0d39ceb7bbe8035dc07655fd56) identifies a pulse by the exact set of time labels in which it is seen. [Completion](https://github.com/eliottcassidy2000/abstract-structures/blob/b753246d175e165ab816b2e052af55f33328d453/cards/marked-ray-escape/lucas-consecutive-meet-closure-exact-size.md), [discarding](https://github.com/eliottcassidy2000/math/commit/1424aee45238e92d6b4f6a26fd08bac9523d2167), and [partitioning](https://github.com/eliottcassidy2000/abstract-structures/blob/a6badffd7b313a60e1652166e2d778dd2d59f34a/cards/marked-ray-escape/lucas-minimum-separable-partition.md) make some reads separate. Here one can keep **every observed consecutive label**, use an invertible row change, and make each pulse pay into at most **two** coordinates, independent of the number of time blocks.

**Theorem.** For any interval of \(K\) consecutive nonnegative Lucas time addresses, the binary matrix of its distinct nonzero presence patterns is row-equivalent to a reduced incidence matrix of a connected two-terminal series-parallel multigraph on \(K+1\) vertices. Repeated patterns can be represented by parallel edges. Accordingly the exact joint price in the independent low-gate relaxation is a group-valued minimum-cost flow on this graph. It admits a tree recursion linear in \(K\) for fixed low-word width, rather than a minimization over exponentially many missing high-block labels. This is an exact pricing theorem about symbolic pulses, not the legality of an assembled Gilbreath route.

## 1. Why the suffix matrix is graphic

For a dyadic \(U\) and \(1\le u\le U\), take the final \(u\) labels in \([0,U-1]\). Reflect their order by \(c=U-1-a\). A pulse indexed by a mask \(m\) has presence entry
\[
 A_{U,u}(c,m)=\mathbf1_{c\mathbin{\&}m=0},
 \qquad 0\le c<u,\quad 0\le m<U .
\]
For \(U=1\) the matrix is one ordinary edge between two vertices. Write \(V=U/2\). If \(u\le V\), the high bit of \(m\) is invisible, so this operation just duplicates every edge in parallel. If \(u=V+r>V\), order the masks with high bit one first. The top \(V\) rows in each half form the complete disjointness matrix on \(V\) masks, which is the invertible Boolean zeta matrix after complementing its row labels. Invert it in those top rows. The bottom block is zero in the first half and \(A_{V,r}\) in the second. The resulting block form is
\[
                   \begin{pmatrix} I_V&I_V\\0&A_{V,r}\end{pmatrix}.
\]
By induction identify the bottom columns with incidence vectors of \(V\) edges \(u_i v_i\) in a graph. Subdivide each such edge by one new vertex with coordinate \(f_i\). The two resulting incidence columns are \(f_i+u_i\) and \(f_i+v_i\), interpreting the deleted root row as zero. A row shear subtracting \(u_i\) from both columns with midpoint coordinate \(f_i\) gives \(f_i\) and \(f_i+(u_i+v_i)\), exactly the block form. Thus this step is just simultaneous subdivision, not an arbitrary binary coding trick. Parallel duplication and edge subdivision preserve two-terminal series-parallel structure. In both cases the vertex number is \(u+1\).

## 2. Glue the upper prefix by actual triangles

For a general interval strip its common high binary prefix. Split at the highest differing bit of value \(L\), obtaining a lower suffix of length \(u\) and an upper prefix of length \(v\), with \(u+v=K\). The lower suffix depends only on mask residues modulo the next dyadic \(U\ge u\) (its other low bits below \(L\) are all set). Use the preceding graph for these \(U\) lower pattern columns \(g_\rho\).

The upper prefix is AND-closed, so use its zeta inverse; the mask with low label \(j<v\) in that prefix produces exactly the upper coordinate \(f_j\). There are then just three kinds of columns:
- a lower-only column \(g_\rho\), present when some low mask \(m\ge v\) below \(L\) has residue \(\rho\) modulo \(U\);
- an upper-only column \(f_j\), from a mask with the split bit set;
- a shared column \(f_j+g_{j\bmod U}\), from that same low mask with split bit omitted.

For each \(j<v\), attach a path of two edges through its new vertex \(f_j\), between the endpoints of the lower edge \(g_{j\bmod U}\). The shear used in §1 changes its two incidence columns to exactly the upper-only and shared columns. Keep an original lower edge iff a lower-only mask exists. If none exists, at least the low mask \(\rho\) is shared, so the original edge has a replacement path and its deletion does not disconnect the graph. Each original edge is simply replaced by a parallel bundle of two-edge paths, optionally with the original edge. The resulting graph is two-terminal series-parallel and has \(u+1+v=K+1\) vertices. Any parallel columns carrying the same pattern can be merged for pricing: the metric is subadditive, so one edge taking the XOR of their assigned words costs no more.

This construction uses only \(O(K)\) edges even if the split bit \(L\) is huge: a lower-only residue \(\rho\) exists iff \(L-U+\rho\ge v\), and there are only \(U\le2u\) lower residues and \(v\) attached paths. No assumption about the borrow length is made.

## 3. Pulse prices become a flow, not an exponential meet completion

Let \(y\) be the measured tuple of low words and let \(d\) be its transform to the reduced incidence coordinates. Restore the omitted vertex demand by taking the XOR of the others. Give each graph edge a low word \(z_e\) with cost \(\ell(z_e)\), the minimum number of low gates whose XOR is \(z_e\). Then require
\[
                      \bigoplus_{e\ni v}z_e=d_v .
\]
This is exactly the shared-pulse pricing program: an incidence column contributes its word at both named endpoints; its type refers to the entire aligned time bank. In particular
\[
 \text{pulse price}\ \ge\
 \left\lceil\frac{\sum_v \ell(d_v)}2\right\rceil
 \quad\text{and}\quad\ge\max_v\ell(d_v).
\]
Neither bound uses more than two charges per pulse, even when a minimum partition into separable banks has many parts.

For the exact cost, take a two-terminal series-parallel parse of the constructed graph. A subnetwork carries a table indexed by its source-terminal divergence word; its sink divergence is then forced by its fixed internal demands. A leaf table is \(\ell\). At a series junction the shared demand determines the necessary second terminal word by XOR, and at a parallel merge take the min-plus XOR convolution of the source tables. When the low-word width is \(q\), this takes \(O(K4^q)\) elementary cost operations once the low metric is given. The row shear and all terminals are explicit; the computation does not introduce arbitrary unknown observed-block values. For a meet-closed bank this reduces to the familiar free choice on a forest of independent incidence columns.

As an exact finite check of the graph construction, for starts \(a=0,\ldots,127\) and interval sizes \(K=1,\ldots,48\), build the suffix graph recursively by parallel doubling and subdivision, then attach the upper vertices as above. The direct masks and graph edge labels have the same nonzero patterns, and the matrix of their measured rows stacked with all graph incidence rows has rank \(K\) in all 6,144 cases. The proof itself is uniform in the interval length and carry.

Archive routes: the [dyadic electrical metagraph](../05-knowledge/results/session36_information_curl_contexts_20261023/metagraph/DYADIC-ELECTRICAL-METAGRAPH.md) turns a tiling record into an actual lattice graph; the [graceful release matching](../05-knowledge/results/dynamics_labeling_entry_20261019/GRACEFUL_RELEASE_AND_MATCHING_SUPPORT.md) uses boundary moves instead of unrelated global reads; [integral tensor-leg separation](../05-knowledge/results/integral_tensor_leg_separation_marked_smith_seam.md) keeps a shared incidence label on both contractions. Here the extra structure is specifically two-terminal series-parallel, not an arbitrary rank certificate.
