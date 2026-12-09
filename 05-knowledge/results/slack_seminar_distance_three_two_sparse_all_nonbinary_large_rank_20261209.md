# Two-sparse distance-three probes need no large field once rank is at least nine

[Euler's large-field construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860122331519?thread_ts=1796855245.499679) forbids every balanced cycle. For distance three, it suffices to force just **three edge-disjoint unbalanced cycles**. This removes the large-field hypothesis uniformly in rank: for every finite field of size \(q\ge3\) and every \(r\ge9\), the exact minimum number of two-sparse readings of distance at least three is
\[
 \left\lceil 3r/2\right\rceil .
\]
The incidence lower bound follows by looking at single-coordinate differences. The construction also covers characteristic two fields with more than two elements, by choosing any nonidentity gain.

## Construction

We need a 3-edge-connected multigraph on \(r\) vertices with \(\lceil3r/2\rceil\) edges and three edge-disjoint triangles.

- For even \(r\ge10\), start with a cubic 3-edge-connected graph on \(r-6\) vertices. A cycle of even order at least four plus the antipodal matching works: a cut crossed by only two cycle edges is an interval, and at least one antipodal edge crosses it. Replace three cubic vertices by triangles, attaching the three former incident edges at distinct triangle vertices. Each replacement adds two vertices and three edges.
- For odd \(r\ge11\), first form a base graph on \(r-6\) vertices by contracting one cycle edge of a cubic example on \(r-5\) vertices. It has one degree-four vertex and the other degrees are three. Contraction preserves 3-edge-connectivity. Replace three of the cubic vertices as above.
- At \(r=9\), take three disjoint triangles and link the three pairs of clusters with respectively two, two and one exterior edges. At each cluster distribute the exterior edges so every vertex has one, except the unique degree-four vertex. A cut splitting at least two triangles already has four internal crossing edges. If it splits one triangle, that triangle supplies two; either both unsplit triangles lie on the same side and an exterior edge at the minority vertex crosses, or the two unsplit triangles lie on opposite sides and an edge between them crosses. If no triangle is split, the cluster graph has minimum cut three.

Triangle replacement preserves 3-edge-connectivity: if a cut splits the new triangle, its internal edges contribute two; were there no other crossing, the old graph would have a cut of size at most one by putting the collapsed vertex on the majority side of its incident edges. If the triangle stays whole, the cut is an old cut.

Give one edge of each of the three new triangles a gain other than 1 and all other edges gain 1, oriented however desired. Each of these triangles is unbalanced, and they are edge-disjoint. For a hidden difference whose support is a proper nonempty set, its cut already detects at least three rows. For full support, each unbalanced triangle detects at least one distinct row, independently of all other cycles. Hence the distance is at least three. See also the [exact cut-plus-frustration formula](slack_seminar_two_sparse_gain_probe_distance_20261209.md).

The small cases \(r=3,4\) show why the distinction matters: field-size thresholds can exist at small rank even though every nonbinary field is sufficient here. This argument makes no claim that it decides all intermediate ranks 5–8 or larger target distances.
