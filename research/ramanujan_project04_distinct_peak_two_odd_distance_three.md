# Distinct native peak-two banks at distance three on odd orders

The [distinct rank/address frontier](https://github.com/eliottcassidy2000/math/commit/dbb37b60f17aee8384fcac3a90469ef8643844bf) starts at distance four. At distance **three**, for every odd g≥7, the same rank/frontier expression holds:
```
ceil(3g/2) ≤ R ≤ binom(g,2)+g,
minimum rank at R = d · max(3g, 2R−g).
```
At g=5, rank 15d is still optimal but the least address count is **9**, not ceil(15/2)=8; the same rank expression works from R=9 onward. These are whole-report addresses, not noisy field values themselves.

## A switched near-antipodal matching

Write g=2m+1 with m≥3. Begin with the cycle on 0,…,2m, and the matching (i,i+m) for i=0,…,m−1, leaving 2m unmatched. Replace the matching pairs (0,m),(2,m+2) by (0,2),(m,m+2). Read every cycle and remaining matching edge, and the singleton at 2m. All names have exactly three incidences. The new chords form two vertex-disjoint triangles with the cycle.

Under a nonzero signed difference, a support edge crossing to its exterior is always detected, as is any edge with nonzero endpoints of the same sign. A proper support containing 2m has at least two cycle cut edges and its singleton. If 2m is outside the support, four cycle cut edges already suffice, so only a support or complement that is a single contiguous arc matters. For a two-edge cut with no matching edge crossing, consider its shorter side of at most m vertices. An unchanged matching edge at distance m cannot fit inside it. Both new short edges cannot fit together: the largest circular gap among their four endpoints is m−1, so an arc containing them needs m+3 vertices. Thus a matching-closed shorter side can only be a short pair, that pair plus 2m, or the isolated 2m itself. The short pair is not contiguous; adding 2m does not fill its missing middle. The only exceptional cut therefore isolates 2m. The other side then contains a complete triangle, so at least one internal edge adds a third detection.

At full support the two disjoint triangles contribute at least one detected edge each and the singleton contributes one more. This proves distance three. Splitting any matching edge into the two endpoint singleton reads adds one address without adding rank or losing distance. The matching covers exactly the names without an initial singleton. After all singleton slots are occupied, add unused pairs. The usual incidence and singleton-count lower bounds give the entire frontier.

The switch is not unique. Any two original matching indices i<j of the same parity work: replace (i,i+m),(j,j+m) by (i,j),(i+m,j+m). Their even lengths j−i give two vertex-disjoint odd cycles that avoid 2m. A shorter arc cannot contain both new chord pairs (their four endpoints need more than m consecutive vertices), and a single chord pair cannot form a contiguous arc even after adding 2m. The proof applies verbatim, giving binom(ceil(m/2),2)+binom(floor(m/2),2) distinct banks with the same labelled cycle and singleton. The (0,2) switch is just the smallest instance.

## The odd order five exception

Eight addresses would force either seven distinct pairs and one singleton or eight distinct pairs. In the first case rank 15 forces degree three at the four other vertices and degree two at the singleton vertex. In the complement of the pair graph the missing edges form a two-edge path centered at the singleton and one disjoint edge. A sign assignment then makes only one pair a detection: give the three vertices of that path one sign, and the endpoints of the disjoint missing edge the other. Together with the singleton that is just two detections. In the second case minimum degree three forces the two missing edges to be disjoint. Put the two endpoints of one missing edge on one side, the other three vertices on the other side. All six possible crossing pairs are present, again leaving only two detections. Two or more singleton addresses cannot reach the incidence bound in eight reads.

Nine addresses suffice: take K_(2,3) and a singleton on each of the three-side vertices. Its pair graph is two-edge connected, while any support confined to the two-side has three pair detections per nonzero name. With ten addresses use the five-cycle and all five singletons. For larger budgets add unused pairs. Thus the rank expression starts at nine, as claimed.

This answers the low-distance odd-order case of the [circulant peak-two question](https://github.com/eliottcassidy2000/math/commit/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81). No full even-order classification at distance three is claimed.
