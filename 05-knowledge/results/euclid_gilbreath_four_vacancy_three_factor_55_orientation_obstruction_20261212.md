# A three-factor four-vacancy cover needs at least 55 rectangles

Let \(D=J_6-I_6\), the directed inequality matrix. Its legal rectangles in a tensor power can be enlarged to products of cuts \(A\times A^c\). Following [Lagrange's exact two-factor bound of 16](https://github.com/eliottcassidy2000/math/commit/6ec781f99423d80151f66207aa4defea714c4458), the first candidate for \(D^{\otimes3}\) is 54. It is impossible. The obstruction is not volume alone: a 54-cover would force two incompatible alignments of the size-two sides.

Call a cut *balanced* if its source has size three, *medium* for source size two or four, and *singleton* for source size one or five. Area deficits from nine are respectively zero, one and four.

## Two ingredients

**No seven-witness half without seven medium cuts.** In a two-factor cover, fix label \(y\) on one axis, not the small side of any singleton there. The cuts having \(y\) on their source and those having it on their target form two families. Each projects onto a double cover in the other axis: for each directed pair in that axis, one cut cannot reach all five partners of \(y\). Thus both families have at least seven cuts. If either family has exactly seven, all seven of its cuts must be medium on the \(y\) axis. This is precisely Lagrange's Fano witness argument, which is local to the seven-member family and does not require the whole cover to have 15 cuts: its seven-cut double cover has witness graph \(K_4\) joined to three independent vertices. The seven nonempty missing-partner subsets for \(y\) must be disjoint along its edges. Four pairwise disjoint nonempty sets must leave room for at least one of the other three sets among the five partners, so each is a singleton, and all three remaining sets are the same singleton. Thus every cut has a two-label side containing \(y\).

**A 27-cut eightfold directed cover is exact and has three same-orientation medium cuts.** Each of the 30 ordered pairs needs eight witnesses. If \(W\) is the sum of areas, \(240\le W\le243\), so no singleton can occur and at most three medium cuts can occur. Let \(S\) be the sum of source sizes. At label \(v\), its outgoing and incoming witness totals \(o_v,i_v\) each are at least 40, and
\[
 o_v-i_v=6\,r_v-S,
\]
where \(r_v\) counts source memberships. Consequently
\[
 6\operatorname{dist}(S,6\mathbb Z)\le\sum_v|o_v-i_v|\le 2(W-240)\le6 .
\]
If the distance is nonzero, \(W=243\) and all cuts are balanced, but \(S=81\) has distance three, a contradiction. Thus \(S\) is a multiple of six. As \(|S-81|\le3\), reaching 78 or 84 requires exactly three medium cuts, all of the same orientation (all source size two, or all source size four). Now \(W=240\) and each ordered pair has exactly eight witnesses.

## The global contradiction

Assume a 54-cover. In each coordinate \(i\), every directed pair induces a two-factor slice of at least 16 rectangles, so the total area in that coordinate is at least 480 and its deficit from \(54\cdot9\) is at most six. In particular there are at most six medium cuts and at most one singleton on any axis.

Fix two distinct axes \(i,j\). Choose any label \(y\) on \(j\) not the small side of a singleton. For each ordered pair on \(i\) apply the first ingredient in that slice to \(y\) on \(j\). Neither half can have seven witnesses since the whole bank has at most six medium cuts on \(j\). Thus the source-\(y\) and target-\(y\) families each cover every ordered pair on \(i\) at least eight times. Volume requires at least 27 rectangles in each family, and because they partition the 54 both have exactly 27. By the second ingredient each family is exact and has three same-orientation medium cuts on \(i\). This holds for every \(i\) using some \(j\ne i\).

It follows that **every** axis has exactly six medium cuts, no singleton cuts, and every directed-pair slice has exactly 16 rectangles. We may now take *every* label \(y\) on \(j\). For each ordered pair on \(j\) and each label on \(i\), applying the first ingredient in that 16-slice shows exactly eight source memberships. The sum of source sizes on \(i\) in the slice is therefore 48. Since it contains no singleton cuts, it has equally many size-two sources and size-four sources on \(i\). Summing these equalities over the 30 ordered pairs on \(j\) is not needed: pick an \(i\)-medium cut. Any directed pair on \(j\) that it covers must also be covered by an \(i\)-medium cut of the opposite orientation. Both orientations therefore occur. By the two 27-cut halves, there must be three of each globally on \(i\).

Now use the splitting statement again, for each label \(y\) on \(j\). The three \(i\)-medium cuts in its source family are one whole orientation group. Therefore all three \(i\)-medium cuts in one group have an identical source set \(B\) on \(j\), and the opposite group has source set \(B^c\). Take any \(j\)-directed pair from \(B\) to \(B^c\). Its slice contains the three \(i\)-medium cuts of just one orientation. This contradicts the equal-orientation rule in that slice.

Hence \(55\le R_3\le64\). The two wheel charts with 162 and 72 identity blocks now require at least 8,910 and 3,960 rectangles, respectively. The chart with 1,728 identity blocks and no four-vacancy factors remains exact at 1,728. These are cover certificate counts, not conclusions about actual prime runs.
