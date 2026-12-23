# Joint star/triangle XOR circuit cost via wedge packing (directory 139)

The [source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000139-p-needs-superlinear-circuits/README.md) motivates gate resource bounds. We address only a direct finite cancellation-free XOR circuit, not its unrestricted circuit theorem or any complexity separation.

Take N=binom(n,2) independent Boolean arc bits x_e on K_n. Outputs are the n vertex-star parities and all T=binom(n,3) triangle boundary parities. A binary XOR gate is cancellation-free when the two input supports are disjoint, so its output support is their union. Gates can have arbitrarily many fan-outs.

**Theorem.** For n≥4 the minimum gate count for all these named outputs is exactly
          2 binom(n,3)+n[n−2−floor((n−1)/2)].
For n=3 it is 4 and for n=2 it is 0. For example n=4,5,6 costs 12,25,52.

Lower bound: each triangle needs its own weight-three output gate and at least one weight-two pair gate computing two of its edges. Select one such pair per triangle. A pair of distinct edges in a triangle belongs to a unique triangle, so these 2T gates are distinct. Each vertex-star computation expands into a binary tree of n−1 distinct input leaves (overlap is impossible due to cancellation-free semantics). It has n−2 gates, at most floor((n−1)/2) of which can be the selected weight-two gates, because such two-edge supports in a tree are disjoint. It cannot reuse any triangle output. Distinct stars share at most one input and hence no nontrivial gate support. This gives the displayed bound even if other unselected intermediate pairs occur.

To attain it, we need choose floor((n−1)/2) disjoint neighbor pairs at every vertex v, with no three-set {v,a,b} chosen at two centers. Each chosen wedge supplies the one intermediate pair for its triangle; all unassigned triangles choose any pair. Then reuse those pair gates in each star, combine their values and any unpaired input. The exact extra cost is n−2−floor((n−1)/2) per star.

## Wedge-packing construction for all n≥4

At n=4, center i chooses the triangle omitting i+1 mod4. At n=5, centers i choose both pairs {i±1} and {i±2} mod5; the ten chosen triangles are distinct. More generally for odd n not divisible by3, the symmetric cyclic pairs work: two distinct centers of a three-term progression can both be its middle term only if the three points form an order-three cyclic coset. This fails for n divisible by3, so an extension is needed.

Suppose an odd m≥5 has a valid perfect neighbor-pairing at each old center. Add two new labels a,b and choose distinct old centers u,v. At every old center except u,v add the pair {a,b}. At u take any old pair {w,z}, replace it by {a,w},{b,z}. At v take old pair {w',z'}, replace by {a,w'},{b,z'}. All original retained wedges remain distinct; each modified wedge contains one new vertex, and no wedge with both new vertices is chosen at u,v.

At center a choose {b,u}, then perfectly match the remaining old labels excluding u, avoiding the one forbidden pair {v,w'}. At b choose {a,v}, then match the remaining old labels excluding v, avoiding {u,z}. These matchings exist because each list has even size at least four; if any initially chosen perfect matching uses the forbidden edge, swap its partners with any other pair. The two new centers' wedges containing both new labels are different and were not selected by the old centers. A one-new-label conflict is impossible except for those two prohibited pairs: u is already matched to b at center a; v is already matched to a at center b. Thus all wedges are distinct and the perfect matching rule extends to m+2.

For even n≥6 start with odd n−1, leave all old pairs unchanged and add a matching of n−2 old neighbors at the new center. Each old center still has exactly floor((n−1)/2) pairs; every new-centered triangle is new. This completes the packing for all n. For n=3 all three two-edge star outputs are required and any one can be extended to the single triangle output, proving cost four.

Replay: constructive induction from n=5 with n=4 direct and even insertion, for every n=4,...,53. Verified 24,450 wedge assignments, all centered neighbor lists disjoint and all global three-sets distinct. The packing proof covers arbitrary n. This is exact for cancellation-free XOR only; cancellations could change the unrestricted optimum.

## Structural links

- [K4 edge/XOR axes and star–triangle selector](https://github.com/eliottcassidy2000/math/blob/abdb2df1dac65f78c1014befefc96fdde522f5f7/07-reflections/lrc-nine-relation-slots-as-k4-edges-xor-axes-and-star-triangle-selector-codex-20260815.md): the two named 3-edge supports are distinct. The joint circuit prices their shared two-edge subexpressions exactly.
- [Moore endpoint wedge packing](https://github.com/eliottcassidy2000/math/blob/abdb2df1dac65f78c1014befefc96fdde522f5f7/05-knowledge/results/moore_endpoint_wedge_packing_20261202/README.md): local wedges were chosen under disjointness and orientation constraints. Here wedges are disjoint only within each center and the triangle carrier has one globally unique owner; this makes the cost formula possible, not an existence claim for degree57.
- [Four-tournament parity return star versus triangle](https://github.com/eliottcassidy2000/math/blob/abdb2df1dac65f78c1014befefc96fdde522f5f7/research/four-tournament-parity-return-star-versus-triangle.md): parity return requires distinguishing those two carriers even on K4. The exact n=4 cost is 12 and all four wedges can be reused.
- Peer [named parity-mask Fourier harmonic](https://github.com/eliottcassidy2000/math/commit/b35c4876874053a24f3cf5e7ea27f87850d869f4): named degree parities and triangle comparisons are distinct observations. Our circuit computes both linear XOR banks, sharing their wedge intermediates; it does not implement that distribution or give its mixing law.

No result about PH noncollapse follows from this restricted resource theorem.
