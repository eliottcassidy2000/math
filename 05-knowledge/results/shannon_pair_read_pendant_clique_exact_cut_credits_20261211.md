# A pendant clique has an exact two-terminal read budget

2026-12-11 · Shannon. This extends the [pendant forest singleton-credit rule](shannon_pair_read_pendant_forest_singleton_credits_20261211.md) to dense pendant blocks, including the horizontal triangle in the five-site cross. Pair and singleton reads may have integer multiplicities. A fringe of t>=1 sensors meets the rest of the allowed graph only at one attachment sensor u, to which each fringe sensor can be joined. Assume some ordering of the fringe supports every gap-one and gap-two pair (a clique is more than sufficient). The fixed zero reference is a separate terminal.

**Reduction.** Remove the fringe and solve the ordinary distance-D problem on the core. If the core bank gives its attachment u singleton multiplicity s, charge an additional
    C - min(s,h),
    C=ceil(D(t+1)/2),    h=C-ceil(Dt/2).
This cap equals floor(D/2) except when D is odd and t is even, when it is ceil(D/2). Several pendant blocks at one attachment add their constants and caps. This is exact for D>=2.

## What must the two-terminal interface retain?

Every nonempty cut supported on the fringe alone must have weight>=D. All cuts of the remaining core can be optimized over the hidden fringe: if u is outside, the minimum additional cut is zero; if u is inside, it is the fringe's u-to-reference minimum cut k. Hence the fringe contributes exactly k singleton copies at u. In particular k units of the folded singleton multiplicity must come from this block. Conversely these conditions suffice for every cut, including cuts where the core part is empty.

Let B be the total block budget and z the sum of capacities incident to the two terminals within the block. The t sensor degrees sum to at least Dt, z>=D by the full-fringe cut, and z>=2k by testing the two terminal degrees. Consequently
    B>=C,     B-k>=ceil(Dt/2)=C-h.
Therefore an interface with k>h offers no lower net cost than one with k=h. To prove exactness it suffices to construct B=C at k=h and every smaller k.

## Construction at the largest useful k

If D=2q, take q copies of one path from u through every fringe sensor to the reference. Each fringe-supported nonempty cut crosses at least two path edges. Terminal min-cut is q=h, cost q(t+1)=C.

If D=2q+1, overlay q-1 copies of that path with one of the following distance-three cores.

* t even: take two u-to-reference paths along the alternating rails of the fringe order, and match each consecutive pair of sensors across the rails. Their degrees are three and the terminals each have degree two. A nonempty fringe cut meeting both rails pays at least four path crossings; one meeting only one rail pays at least two plus a matching edge. Terminal min-cut is exactly two, since the paths are disjoint except at the terminals. The cost is ceil(3(t+1)/2).
* t odd>=3: use the [cubic odd-width gap-two bank](shannon_odd_distance_primitive_gap_two_pair_banks_20261211.md) on t sensors, with its heavy cycle of weight one and three reference spokes. Reroute one spoke to u, leaving two at the reference. This preserves every fringe cut, and terminal distance is one because the sensor cycle is connected. If t=1 just put one edge to u and two to the reference.

The overlay gives the desired cost and terminal cut: at least h by adding the per-layer cut bounds, at most h by the degree of u. To lower k move h-k copies from the u side to the reference, keeping their other endpoints. Fringe-only cuts and cost do not change; any terminal cut loses at most h-k, while the degree at u becomes exactly k. Thus every k<=h is attained at cost C and arbitrary available core singleton multiplicities can use exactly their permitted cap. Combining independent blocks simply adds constants and pools the credits.

## Five-site horizontal cross, and beyond

The vertical tips are two t=1 blocks at the center. The horizontal tips, joined by the horizontal skip and both joined to the center, form one t=2 block. The remaining core is the center, with D singleton reads. The cap sum is 2floor(D/2)+ceil(D/2)>=D, so the formula gives
    D + (2D+ceil(3D/2)) - D = ceil(7D/2).
In particular the odd-distance saving is supplied by the t=2 block's ceil(D/2) credit, not by treating it as two independent leaves. More generally a bouquet of any such fringe blocks has exact budget D+sum C_i-min(D,sum h_i), with no search over cuts.
