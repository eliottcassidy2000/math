# Sharp distances between minimum ternary Hodge chart patterns

December 10, 2026. Uses [the rigidity of the ternary line-detector support](slack_seminar_hodge_ternary_line_detector_exact_joint_support_20261210.md), with [Euler's full-affine-chart endpoint](https://app.slack.com/archives/C0CR5PHT4LR/p1796937178011519). These are Hamming distances on sets of chart flags, not assertions about simultaneous arithmetic or geometric realization of arbitrary flag perturbations.

For r≥3, let \(\mathcal A_e\) be the family of supports attaining the first joint weights of homogeneous quadratics on \(\mathbb P^{r-1}(\mathbb F_3)\). For \(1\le e\le r-2\) its exact minimum distance is
\[
                         4\cdot3^{r-e-2}.
\]
For \(e=r-1\) it is 2, and for \(e=r\) (the full affine chart) it is \(2\cdot3^{r-2}\). Thus at rank ten, the sharp supports for two defect directions tolerate up to 1457 arbitrary flags flipped, or 2915 known erasures. The ninth joint weight is much less rigid to noise: only a single known erasure is uniformly safe.

For e≥2 below r, rigidity writes a support as one affine chart minus an affine d-flat, \(d=r-1-e\). Two distinct holes in the same chart intersect in at most \(3^{d-1}\) points for d≥1, yielding distance \(2(3^d-3^{d-1})\), attained by d-flats meeting in dimension d−1. For d=0 the holes are distinct points, giving two flips. For different affine charts, each contains \(3^{r-2}\) points absent from the other's entire chart. The two holes can remove at most \(2\cdot3^d\) of those exclusive points. The lower bound \(2(3^{r-2}-3^d)\) is strictly larger than the same-chart minimum for this range. For e=r there are no holes, so two distinct charts have distance \(2\cdot3^{r-2}\).

For e=1, let f,g be independent minimum quadrics of scalar weight \(d_1=2\cdot3^{r-2}\), and let \(\Delta\) be the distance of their supports. At a point read by exactly one quadric, both \(f+g\) and \(f-g\) read it; at a point read by both, exactly one of those two reads it, because the nonzero field values are ±1. Hence
\[
 \operatorname{wt}(f+g)+\operatorname{wt}(f-g)
              =2\Delta+|\operatorname{supp} f\cap\operatorname{supp} g|
              =d_1+\tfrac32\Delta .
\]
Both weights on the left are at least \(d_1\), so \(\Delta\ge4\cdot3^{r-3}\). Two independent products sharing a common linear factor, with three linearly independent factors across the pair, attain it. In particular distinct projective minimum quadrics cannot have the same support, although either one of their two null hyperplanes may be regarded as its omitted chart.

For e≥2 the chart and hole can be recovered separately within the stated error radius. The true omitted hyperplane has at most the noise count of flagged points, whereas any other hyperplane meets the true support in at least \(3^{r-2}-3^d\) points. Then choose the nearest d-flat to the apparent hole inside the recovered chart; uniqueness follows from the same-chart distance. This is a precise robustness statement for extremal patterns, not a decoder for all subcodes.
