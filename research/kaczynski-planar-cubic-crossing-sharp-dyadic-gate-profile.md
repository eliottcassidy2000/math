# Scale-by-scale optimal carry count in planar cubic dyadic crossovers

This sharpens [Shannon's Jordan crosscut lower bound](https://github.com/eliottcassidy2000/math/blob/28156d6b5cc1625cebc5e8e9d68f6f0e70b6/research/shannon-planar-cubic-crossover-ratio-lower-bound.md) and [the parsimonious occupancy-switch upper construction](https://github.com/eliottcassidy2000/math/blob/ce9f2317c08d57976543da5221e73fd410a720f1/research/kaczynski-planar-cubic-dyadic-crossover-occupancy-switch.md). It also extends the [multiwire block discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1797967336889919) with a cost at each scale, rather than assuming different crossings are disjoint.

Consider a planar subcubic acyclic directed network in a disk, with four alternating degree-one boundary ports. All arc weights are c times powers of two. Suppose both individual-wire selections exist, with high weight W and lower weight V, where m=W/V=2^r>1. The high-only and low-only flows each must be balanced except at the specified terminals.

## Exact split/merge profile

In *every* high-only selection, at every scale t=2V,4V,...,W there are at least W/t active split stars of type t -> t/2 + t/2, and at least W/t reverse merge stars. Thus there are at least m-1 selected splits and m-1 selected merges at scales above V. The binary splitter and merger trees in the occupancy crossover attain these bounds simultaneously at every scale. This is a sharp multiscale gate count, not just an asymptotic size estimate.

Proof. Fix any directed inlet-to-outlet path L in the low-only flow. Every edge on L has weight <=V, because an acyclic positive flow of total V decomposes into source-sink paths. L is a simple embedded crosscut separating the two high terminals. Every high directed source-sink path must meet L, and since the maximum degree is three it must share an edge with L: at an interior common vertex two edge-disjoint path passages would need four incidences.

For fixed t>V, let R_t be the vertices reachable from the high inlet along selected high-only edges of weight >=t. The high outlet is not in R_t, since otherwise there would be a high path using only such edges and hence avoiding all edges of L. Sum balance over R_t. Net outflow is W; every selected edge leaving R_t has weight <t by reachability. The tail of such an edge is not the high inlet, and has some selected incoming edge with weight >=t. At a cubic interior vertex conservation and the pure dyadic weights force it to be a split: a single input of weight exactly t and two outputs t/2. (One input and one output would have equal weight, and two inputs into the smaller outgoing weight cannot balance.) Each such split pays at most t of the outgoing cut mass, so at least W/t distinct t-splits are necessary. Reverse all arrows and use reachability from the high outlet for the merge argument. Different scales and split/merge types have disjoint vertices. Summing W/(2V)+...+1 gives m-1 each.

## Stronger geometric vertex bound

Every one of the necessary scale-t gates above is **off L**. Indeed any directed path through a split or merge gate must use its unique high-weight leg, and L has no edge above V. Shannon's lower bound simultaneously requires at least 2m internal vertices *on L* (m charged at each shore). The two families cannot overlap. Hence every such gadget needs at least

    2m + 2(m-1) = 4m-2

internal vertices, even without requiring the both-active state.

If the both-active boundary word also lifts, equality 4m-2 is impossible, so at least 4m-1 internal sites are needed. Here is the equality obstruction. Equality forces exactly 2m internal sites on L, all with a high-selected off-path incidence of weight V, and all off-L interior sites must be the required high-scale split and merge gates. Every t-split is then reachable from the high inlet by selected edges of weight >=t: otherwise there would not be enough t-splits to pay the cut. Its predecessor at weight t cannot be a t-merge, since that has incoming legs below t and is unreachable by such a path. Its predecessor is therefore a 2t-split (or the boundary inlet at t=W); there is no ordinary off-L site, and no path site has weight t. Thus all these split stars are connected through the selected split tree to the high inlet, so they remain fully on whenever that inlet is active. The reverse argument does the same for every merge tree. Every charged off-path V leg is attached to one of these forced stars (neither high terminal has weight V).

In the high-only selection the first internal vertex of L must receive its off-path current from the high-inlet shore, since the low input edge is off and the selected current must exit along L. Its two path edges have weight <=V, and the high-selected off-path current is V. In the both-active word the low inlet edge is also on; the forced high off-path input of weight V and a positive low-path input would have to exit along one edge of weight <=V, impossible. Thus equality fails. No exact optimum for total vertex count beyond this lower bound is asserted.

The result gives a structural reason that polynomial-bit weights alone cannot justify a polynomial planarization by arbitrary acyclic cubic boxes: a weight ratio 2^r already forces exponentially many carry stars in r. However the original exact-cover compiler has polynomially bounded numerical weights, so its reduction remains polynomial. At a four-valent unequal-scale crossing the linear ratio cost disappears, exactly the earlier degree-three versus degree-four distinction.

## Multiwire consequence

If there are multiple low-only paths and a high-only path with alternating boundary positions, the above per-scale count applies to *any one* of those low-only crosscuts. Taking the smallest available V gives the strongest mandatory gate profile. It does not sum those gate counts without a disjointness hypothesis; one split tree can service several crossings. If the low paths can be chosen pairwise vertex-disjoint, Shannon/Euler's shore charges sum over them. At each t greater than their maximum weight, all necessary gates at that scale lie outside every such low path, so these off-path gate counts can be added to the aggregate shore charges. This is a new joint lower bound that does not double-charge vertices.

## Cross-session sources

* [Prime-power Vandermonde one-unit Smith defect](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005): the full sorted residue-tree profile retains which Smith indices move, not only determinant loss. Here every t contributes a separately sharp quota.
* [Gilbreath divisor-tier unimodular routes](https://github.com/eliottcassidy2000/math/commit/80b08f1bd8aa46736085038598a22cd6c62aa2ae): a fresh local divisibility chart pays a genuine toll at each level. Our reachable set R_t is the comparable fresh cut fixing the scale of the toll; the height of a path is not determined by its terminal signature.
* [Pollock sharp taller-center triple envelope](https://github.com/eliottcassidy2000/math/commit/945edceb0242d9b363fe5ba27d2b7a56fea62cf6) distinguishes one common selector from independently optimized offsets. Here the single high-only selection must attain every gate quota at once, and the explicit splitter tree is the common optimizer.

This is a graph-theoretic degree-and-scale resource theorem for a weighted balance relaxation, not a lower bound for arbitrary planar reductions, actual tournament J tables, or an absolute-shtuka height theorem.
