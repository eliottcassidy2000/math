# One marked binary-lift Gram recovers every old physical edge, and its inverse is a positive block Laplacian

The [all-order alphabet tomography kernel](https://github.com/eliottcassidy2000/math/commit/dc331a1f7d6646e3fe1318d6be33088320b34a57) forgets binary adjacency even with every named slot allocation. The missing observer is simple: retain pairwise CORRELATION of the added bit, rather than its total lift count. One appended binary alphabet, with one additional pairwise Gram matrix, recovers the full physical block tree, including every invisible binary seam.

Let H be any sharp pair-forest carrier on N>=2 named old words. It is a block tree of cliques. For an actual sharp lift by one binary coordinate, precisely one old word w splits into two words (the two new bit values); every other old word u has one new bit. Give the lift sign vector z in R^N by z_w=0 and z_u=+1/−1 according to that bit. For fixed w let C^(w)=mean zz^T over all lifts splitting w (uniform only within this fiber). Define the center-balanced matrix
 G=Σ_w C^(w).
This is a positive semidefinite Gram on the SAME old physical words. A single uniform average over all lifts works too, with known nonuniform weights (below).

**Theorem.** Let B(u,v) be the set of blocks along the unique incidence-Steiner path between distinct words u,v. Then
 G_uu=N−1,
 G_uv=N−|union_(B∈B(u,v)) B|.
Consequently
 D_uv=G_uu+G_vv−2G_uv=2Σ_(B∈path)(|B|−1).
D is a weighted block-tree metric. Two distinct old words are adjacent in the actual old block graph iff no third old word k has D_uk+D_kv=D_uv. Thus the marked Gram recovers all physical edges that the entire lift-count polynomial forgets. It recovers the maximal cliques as well; no claim about old color labels is made without supplying them.

## 1. Bit assignment is a named branch observation

For a fixed split w, the complete lift construction is: give each old neighbor v of w its independently chosen bit; within each old block containing w, distribute the other block vertices between the two split copies according to those bits. All branches attached to those vertices carry the same bit. Old blocks not containing w are unchanged. This is exactly the single-binary specialization of the [simultaneous heterogeneous lift kernel](https://github.com/eliottcassidy2000/math/commit/3b56c85db2b0849d145b310f915b4838ef2588e0): after deleting the single new coordinate edge, the split block attachments are free choices and old-only paths carry one constant bit. Conversely each such assignment is a sharp lift, with no extra duplication of the old labels. The count is 2^deg(w), agreeing with the prior one-bit lift formula.

If u or v equals w, z_u z_v=0. Otherwise look from w in the incidence tree. When u,v lie on the same neighbor branch after reserving EACH other word of every incident clique as its own exit, their bits are identical and mean product1. When they leave through different exits, the bits are independent fair choices and their mean product0. This second case occurs exactly when w is in at least one block on the u-to-v incidence path: if w itself lies on the path it separates the two exits; if it is off the path but in a path clique it still sees the two distinct neighbor words of that clique. If it is outside the whole path-block union, the two words share a single exit. This proves the Gram entries and the formula, since a path-block union has size 1+Σ(|B|−1).

D can be realized on the true incidence tree by assigning every edge between a block B and one of its words length |B|−1. All lengths positive. Distances add along its unique paths, and equality through a third old word holds iff that word sits on the incidence path. A same-block pair has no interior old word; every different-block pair does. This proves exact reconstruction.

## 2. An unbalanced single average also suffices

If instead take the unnormalized Gram C=Σ_all_lifts zz^T, put w_v=2^deg(v) and W=Σ_v w_v. Then
 C_uu=W−w_u,
 C_uv=W−Σ_(x∈union of path blocks) w_x.
The induced squared distance C_uu+C_vv−2C_uv has incidence-tree edge lengths W_B−w_v>0 on v−B, with W_B=Σ_(v∈B)w_v. The same exact adjacency test holds. One need not isolate centers or independently renormalize them. In particular there is no small-probe ambiguity from total counts of the split centers themselves.

## 3. A positive matrix inverse gives a second reconstruction and exact determinant

Let J=I−11^T/N. The induced D is a tree resistance metric, with incidence-edge resistances |B|−1. Eliminate each Steiner block center by Schur complementation of the weighted incidence-tree Laplacian. The resulting effective Laplacian L on the actual old words has conductance 1/[b(b−1)] on every pair of a size-b block, zero elsewhere. Indeed the b equal conductances 1/(b−1) into the center give Kron-reduced pair conductance (1/(b−1))²/(b/(b−1)). Resistances between old words are unchanged. For any connected weighted Laplacian the resistance matrix has R_uv=L^+_uu+L^+_vv−2L^+_uv, where L^+ is its inverse on the zero-sum space and zero on constants. Double centering therefore gives
 J G J = L^+.
This is a direct positive-to-discrete inverse in the named physical frame, not an abstract similarity ambiguity. Inverting on the zero-sum subspace recovers every block edge from the nonzero offdiagonal weights, even without examining metric triangle equalities.

Its pseudodeterminant is explicit. All weighted spanning trees of a block graph independently choose a spanning tree within each block (there is no other cycle). Cayley gives b^(b−2) choices, with b−1 edges of weight 1/[b(b−1)]. Their product is 1/[b(b−1)^(b−1)]. Matrix-tree gives pseudodet L=N prod_B 1/[b(b−1)^(b−1)], so
 pseudodet(J G J)= (1/N) prod_B b(b−1)^(b−1).
In the earlier invisible binary-seam fiber this determinant agrees exactly (as expected from the block-size histogram), while the actual positive Laplacian sees the positions of every edge.

For the unbalanced one-average C, the same inverse holds with conductances c_v=1/(W_B−w_v) into each Steiner center, and Kron pair weights c_u c_v/Σ_(v∈B)c_v. Thus both observers recover the graph as an actual Laplacian, not merely a distance table.

## 4. Exact replay and the old collision

Consider Erdős's common triangle 012 with binary edges {03,34,35,46} versus {04,43,35,36}. All named and aggregate lift counts agree forever. The unbalanced one-bit Gram has same weights [8,4,4,8,4,2,2], total 32, but C_03=16 versus12 and C_04=12 versus20. Exact matrices, distances and reconstructed edges:
{"a":{"W":32,"weights":[8,4,4,8,4,2,2],"C":[[24,16,16,16,12,14,10],[16,28,16,8,4,6,2],[16,16,28,8,4,6,2],[16,8,8,24,20,22,18],[12,4,4,20,28,18,26],[14,6,6,22,18,30,16],[10,2,2,18,26,16,30]],"D":[[0,20,20,16,28,26,34],[20,0,24,36,48,46,54],[20,24,0,36,48,46,54],[16,36,36,0,12,10,18],[28,48,48,12,0,22,6],[26,46,46,10,22,0,28],[34,54,54,18,6,28,0]],"ed":[[0,1],[0,2],[0,3],[1,2],[3,4],[3,5],[4,6]]},"b":{"W":32,"weights":[8,4,4,8,4,2,2],"C":[[24,16,16,12,20,10,10],[16,28,16,4,12,2,2],[16,16,28,4,12,2,2],[12,4,4,24,20,22,22],[20,12,12,20,28,18,18],[10,2,2,22,18,30,20],[10,2,2,22,18,20,30]],"D":[[0,20,20,24,12,34,34],[20,0,24,44,32,54,54],[20,24,0,44,32,54,54],[24,44,44,0,12,10,10],[12,32,32,12,0,22,22],[34,54,54,10,22,0,20],[34,54,54,10,22,20,0]],"ed":[[0,1],[0,2],[0,4],[1,2],[3,4],[3,5],[3,6]]},"count":500}
The replay also sampled 500 random mixed block trees of 2−9 words, enumerated every one-bit lift by independent neighbor assignments and reconstructed the entire actual labeled block graph from D. Zero errors. This finite check supplements the general incidence-tree proof.

## Archive connections

- [64-tiling weighted Sudoku shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md), [named Hamming/forest reconstruction](hadamard-pairwise-forest-arbitrary-alphabet-root-positivity-mixture-20261223.md), and [positive 1200-line spectral reconstruction](hadamard-five-modular-shell-rank-seven-association-eigenmatrix-20261223.md) all distinguish genuine physical overlap from a scalar aggregate. Here a two-point read completely solves the invisible binary seam for EVERY old sharp carrier.
- [Same-mark Smith transport](hadamard-split-two-shore-smith-order-all-precision-aut-count-20261223.md) and [integral cyclotomic height-one gluing](hadamard-prime-power-cyclotomic-global-height-one-marked-bank-20261223.md) supply the broader comparison of positive and named integral coordinates. The present inverse is an exact finite graph analogue of arithmetic gluing, not a claim of absolute shtuka existence or an unrestricted Chan–Pak count.
