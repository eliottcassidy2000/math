# An additive family of physical arc flips is a matching

**PROVED for every tournament.** Suppose flipping any subset of a fixed family of physical arcs changes the ordinary Hamilton path count by the sum of their individual gains. No two of these arcs have a common vertex. More quantitatively, for consecutive physical edges \(av,vb\) the mixed difference in the four counts has magnitude at least
\[
                         2H(T-\{a,v,b\}).
\]
The empty tournament has one empty path. The bound is sharp at every order. The incident-arc bound and matching consequence are inherited from [THM-5272, one-head cut form](../../../01-canon/theorems/THM-5272-cut-form-and-bank-rigidity-for-one-head-over-a-base-the-commutator-carry-of-the-dyadic-and-triadic-steps-and-27-63-1473-1729-in-the-descent-tree.md) and the [star-seam correction bank](../chanpak_gap_star_ports_20261122/README.md). The argument below gives an insertion certificate and its extension to a path of any length. This is a restriction on individual tournaments. The earlier [linear-forest formula](../hyperelliptic_kernel_catalan_20261129/WEDGES.md) measures averages conditional on wedge parity, with the remaining physical orientations sampled.

Fix as positive directions \(a\to v\to b\), set each edge bit to 1 in its positive direction, and take the difference \(H_{11}-H_{10}-H_{01}+H_{00}\). A permutation contributes to both finite differences only when it traverses the entire wedge. It visits the three vertices consecutively, either forward or backward. Both orders have positive sign, so the difference counts all compatible placements of either order. All arcs from the middle vertex to outside vertices disappear from this count. Changing the orientation convention of one coordinate reverses its sign.

Here is the lower bound. For each Hamiltonian order \(u_1,\ldots,u_m\) on the remaining vertices, insert the block in either direction into its \(m+1\) gaps. Write \(A_i=[u_i\to a],B_i=[u_i\to b]\) with initial boundary flags \(A_0=B_0=1\) and final flags \(A_{m+1}=B_{m+1}=0\). The number of legal insertions after position \(i\) is
\[
 A_i(1-B_{i+1})+B_i(1-A_{i+1})
 \ \ge\ (A_i+B_i)-(A_{i+1}+B_{i+1}).
\]
Summation gives at least two. Deleting the marked block recovers the original order and the gap, so all these witnesses are distinct. There can be further placements whose deletion breaks a path. Equality holds if all outside vertices beat both ends, since only placements at the very end are then possible. In particular a physical cube of dimension \(k\) with all its square differences zero needs at least \(2k\) vertices.

## An arbitrary path of switches

For a simple marked path \(a=v_0,\ldots,v_k=b\), orient the positive directions along it. The full order-\(k\) mixed difference of \(H\) is
\[
                              N_{ab}+(-1)^k N_{ba}.
\]
Here \(N_{ab}\) counts Hamilton paths through the arc \(a\to b\) in the smaller tournament with the internal marked vertices deleted and that arc set to \(a\to b\); \(N_{ba}\) uses the opposite setting. Every surviving permutation traverses the marked path contiguously. Contract its interior, retaining its two distinct end vertices. Expansion is an inverse, and flipping the orientation of all \(k\) edges contributes the displayed sign. For odd \(k\) this is exactly the one-arc gain on the smaller tournament, since paths avoiding the arc cancel. For even \(k\) the same insertion proof gives magnitude at least twice the number of paths on the complement of the whole marked path. The older three-edge case counted the two exterior slots separately. [Three-edge overlap formula](../chanpak_cech_perfect_seams_20261122/OVERLAP.md)

For the proposed third correction, sharing even one endpoint of an existing physical correction therefore forces curvature. Disjointness of the three arcs passes this test. The [nine-site census](CUBE.md) shows that the four Hamilton path counts still do not form the three required squares at a common lower corner.
