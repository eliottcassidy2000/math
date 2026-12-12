# Stability at the sharp guard constant: remove the hubs, then almost every pair has one center

Extend [Shannon's sharp anchor count and polarity graph](quartet_polarity_sharp_guard_constant_20261212.md). Any anchor graph using (1/2+o(1)) n^(3/2) anchors and allowing guarded pentagons to pack all but o(n²) comparisons is asymptotically regular in L1 and has uniform sparse cut discrepancy o(n^(3/2)). After deleting o(n) high-degree hubs, almost every pair has exactly one common anchor neighbor. **Without trimming, the common-neighbor conclusion is false:** adding one universal anchor hub to a polarity construction preserves the sharp leading count and packing but gives almost every old pair a second center.

This is stability of the guarded-packing architecture, not uniqueness of a polarity graph or a stability claim for arbitrary rooted-quartet designs.

## Exact slack inequality

Write r=sqrt(n−1), N=n(n−1)/2, E for the number of anchors, and S for the number of comparisons covered by the guarded packing. Use Shannon's center counts c_v: each guarded pentagon containing v certifies exactly one comparison centered at v, and uses two packed comparisons incident with v. If d_v is the anchor degree, then

    sum c_v = S,
    2c_v ≤ min[d_v(d_v−1), r²−d_v].

The uncovered nonanchor incidence budget is U=2(N−E−S). The center slack is sigma=(r−1)E−S≥0. At a low-degree vertex (d_v<=r), the uncovered incidence is at least r²−d_v²≥r(r−d_v). At a high-degree vertex (d_v>=r), twice its center slack is at least r(d_v−r). Summing these *different* charges, not using mean degree alone, gives

    sum_v |d_v−r| ≤ (U+2 sigma)/r.

When E is asymptotically sharp and S=(1−o(1))N, both budgets are o(n²).

## Trim the hubs and count exact common centers

Put xi=(U+2 sigma)/(n r²) and t=sqrt(xi)+1/r. In the nontrivial regime t=o(1), trim all vertices with d_v>(1+t)r: there are O(t n) by the L1 bound. Keep their labels as isolated vertices if convenient. At most O(t n r) anchor edges are removed, since their sum of excess degrees is at most xi n r. Discard guarded pentagons touching these vertices. Each removed label lies in at most (n−1)/2 packed pentagons, so O(t n²) packed comparisons are lost. Therefore all but O(t n²) unordered pairs still have at least one common neighbor in the trimmed anchor graph (remaining packed comparisons keep their certified centers). The anchor pairs themselves account for only O(n^(3/2)) pairs, already allowed by t>=1/r.

Write c(u,v) for the new common-neighbor count. Its total over unordered distinct pairs is the number of wedges, at most n(1+t)^2 r²/2=N+O(t n²) by the degree cap. Let Z count zero-center pairs. The *total extra multiplicity* of the positive pairs is

    sum_(u<v) (c(u,v)−1)_+ = total wedges − (N−Z) = O(t n²).

Thus sum_(u<v)|c(u,v)−1|=O(t n²). This is a stronger statement than merely bounding the number of exceptional pairs.

## Uniform cut discrepancy

For any set X of labels write m_v=|N'(v) intersect X| in the trimmed graph. The degree L1 bound, including the removed anchor edges, gives

    sum_v m_v = r |X| + O(t n r).

The common-center estimate and the diagonal degree terms give

    sum_v m_v² = |X|² + O(t n²).

Consequently sum_v (m_v−r|X|/n)²=O(t n²), uniformly in X. Cauchy–Schwarz on any set Y yields the oriented cut count

    sum_(v in Y) |N'(v) intersect X|
        = r |X||Y|/n + O(sqrt(t) n^(3/2)).

Adding back the O(t n r) deleted edges costs no more than the same error even if X,Y overlap (the oriented count may count two directions). Thus the original anchor graph has the same uniform cut discrepancy. In terms of the relative slack, the error is O((xi^(1/4)+n^(−1/4)) n^(3/2)). No spectral or incidence rigidity stronger than these estimates is asserted.

## Why an untrimmed exact-center theorem would be wrong

Use a polarity graph on n−1 labels with its near-perfect packing, and adjoin one label anchored to every old label. This costs only n−1 new anchor edges, and leaves every packed pentagon on the old labels valid. All but o(n²) old pairs are nonanchors and used to have exactly one center; they now have two. The extra universal label is precisely the kind of hub the trimming step must remove. It contributes only o(n^(3/2)) to the anchor budget and does not contradict the sparse cut estimate.
