# A seven-contact row forces a 7×7 overlap grid in a saturated completion trade

Use the [175-pair bound](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e) for two saturated completions of the same labeled exterior D. Remove the common pairs. A row v sees the same number t of changed pairs in either completion, with t=0,7,8,9. The following is a stronger local test of an occupied row than the scalar inequality t≥7.

## Each new endpoint carries a design on 56 sites

Fix a new traded endpoint support Q and intersect it with the old traded *single-endpoint* supports. Keep the resulting sets as labeled blocks, including singleton blocks if counting replication. Every pair of sites of Q lies in exactly one block: their outside distance is at least three, so in the old completed Moore graph their unique common neighbor is an old endpoint. It cannot be a common endpoint, since each common endpoint support intersects Q in one site by the new completion. Thus these old intersections form a pairwise balanced design on 56 sites, with block sizes at most nine by the cross-packing overlap bound.

At a site v of Q, precisely t old blocks are incident. Their sizes b_j satisfy sum(b_j−1)=55. When t=7 the only possibility is six blocks of size nine and one of size eight, since the total sizes are 62. This uses the full common-neighbor condition rather than only a spectral norm.

## At seven contacts the two design views share a grid

Name the old contacted endpoint supports at v P_1,…,P_7, and the new ones Q_1,…,Q_7. From the design in each Q_j, the 7×7 matrix |P_i∩Q_j| has six 9s and one 8 in each column. By reversing old and new, the same is true in every row. The 8s form a permutation matrix. Thus, after relabeling, the intersections are 9J−I.

Within either completion, these seven same-view supports meet pairwise exactly in {v}. Hence the 49 cells (P_i∩Q_j)\{v} are disjoint: the seven diagonal cells have size seven, the other 42 have size eight. Their total is 385. Moreover, each cell row has size 55, so they exhaust P_i\{v}; similarly each column exhausts Q_j\{v}. The two closed-neighborhood perspectives really share the identical union of 386 exterior vertices. This grid is a support-incidence chart, not the 56×56 edge-rooted Moore grid.

The mates have their own rigid cross-address data. Write P_i' and Q_j' for the forced partners. For any distinct endpoint supports P,Q, symmetry of the closed-neighborhood operator E=I+D gives
  |P∩Q'|=|P'∩Q|,   |P∩Q|=|P'∩Q'|.
If |P∩Q|=9, then |P∩Q'|=0. To see this, there are 47 replacement centers on each side. The old packing argument forces each removed center to cover 48 sites of its closed neighborhood by the replacement packing. Since only one of the 47 replacement centers can be adjacent, that adjacent center must exist. Apply the argument in both directions. Thus no site of P\Q is left uncovered by Q; its uncovered packing is Q'. (Common sites are also covered.) If instead i=j, let s=|P_i'∩Q_i|. The signed column expansion on the row v, oriented toward the endpoints it contacts, reads
  56=∑_i (|P_i∩Q_j|−|P_i'∩Q_j|).
This follows by taking signed column inner products in the common squared norm 112. Here six terms are 9 and the remaining term is 8−s, so s=6. Consequently each old mate support P_i' meets the displayed grid in exactly six sites, one in each offdiagonal cell of column i (and none elsewhere). Indeed it is disjoint from P_i and meets each other old P_k in at most one site; its total intersection with the only possible new column Q_i is six. Symmetrically each new mate Q_i' selects the six offdiagonal cells of row i.

The 175-bound is unchanged. This replaces a hypothetical sparse changed row by a literal flagged block chart with exact cells and mates, available for pruning the first remaining trade sizes.
