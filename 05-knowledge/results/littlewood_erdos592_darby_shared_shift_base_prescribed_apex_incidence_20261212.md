# Actual Darby overlaps: a shared shift base with arbitrary apex–satellite incidence

2026-12-12. This instantiates a shared-base case of [Euler's common-base recovery test](https://github.com/eliottcassidy2000/math/commit/89863f4374d9a6fe3e754f3c1b6c491e93dc60a5) on [Darby's actual Γ₁](https://doi.org/10.1006/jctb.1999.1903). It follows the [induced shift graph lift in one forward link](https://github.com/eliottcassidy2000/math/blob/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f/05-knowledge/results/littlewood_erdos592_darby_actual_forward_links_induced_shift_graphs_20261212.md).

**Theorem.** Fix any shift graph S_s, any finite number a of distinct apices, any finite number b of satellites, and any a-by-b binary incidence matrix M. There is an induced graph on these three named parts in the actual Γ₁ host with the following edges and no others:

* the shift graph on the common base, and every edge from each apex to its vertices;
* precisely M's edges between apices and satellites.

The apices are independent. The satellites are independent and anticomplete to the base. Each apex comes before every base vertex and satellite in the host's lexicographic order. Thus one actual shared shift base can support different marked forward sections simultaneously. The extra vertices do not introduce cross-patch triangles; this theorem does not supply a role-changing overlapping **base edge** on two large charts or yield a #592 obstruction.

## Legal schedule

Start with the known one-apex lift. In the top selector of its outer vertex A, reserve b additional ω² blocks after the initial complete block and the active block that contains the whole shift base. This selector can be any sufficiently large label, and the later appended blocks do not alter that lift. Finish all base vertices before proceeding to these extra blocks. Reserve one extra block for each satellite D_j.

Within the jth extra block, choose four gaps for D_j by the single-pair version of the lift. Use two gaps in the ordinary portion of one ω countdown before its closing triangle mark, and two gaps in the ordinary portion of the next countdown. Between consecutive selected gaps the three A-internal words are ordinary, then triangle-bearing without a box, then ordinary. The four D_j runs each finish at least one complete ω² block of D_j, so each has a box. Its top selector can be large; the fourth run completes any extra D_j blocks. The outer A runs have boxes from the preceding and closing blocks. Labels can all remain increasing in the merged numeric schedule: finish the finite program in a gap before choosing the next A label. This makes A→D_j. Distinct satellite spans are disjoint, and all are after the base spans, so no satellite is adjacent to any other satellite or base vertex: disjoint spans cannot have the required nine alternating runs.

Now record one adjustable A coordinate e_j immediately before the first selected gap in the jth block. Choose it at an ordinary finite countdown step, whose residual transition is independent of the actual numeric label. Let d_j be the first numeric label of D_j in that gap. Thus e_j<d_j<the next A coordinate. To make a copy of A, either keep e_j or replace it by d_j, independently for each j. This replacement preserves the strict increase of A's own labels and all of its residual ranks and marks. It spoils the pair with D_j exactly by violating Darby's required disjointness. It does not affect A's other pairs: for those vertices the moved coordinate stays in the same exterior region and retains its mark. Choose the replacement on row i exactly when M_(i,j)=0.

All resulting apices share their initial label, hence no two are joined. Even identical incidence rows yield distinct apices: independently choose their final coordinate, in the final countdown step, from arbitrarily large different labels after all satellite spans. This does not alter any wanted relation. Passing to the chosen vertices gives the induced graph asserted above.

## Failure probe

The essential distinction is between moving an exterior coordinate and letting it collide with a neighbor's coordinate. If one deletes the disjointness clause and treats shared labels as merely the same abstract interleaving, the incidence selector is not justified. Conversely the operation cannot create an edge inside an apex pair: the common initial coordinate already prevents it. This gives actual bipartite incidence flexibility, not a lift of an arbitrary two-cone overlap. To test a joint law with a changing edge role, the additional vertices must themselves carry compatible link edges, rather than isolated satellite spokes.
