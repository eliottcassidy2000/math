# Reflection closes the fourth fixed boundary; a fresh arc handles the low-lie tail

At target rank-three distance q+3, [the even-field external fan](https://github.com/eliottcassidy2000/math/blob/8f60d4a877f7ca5e7911402ffdfad3927202fae9/research/project11-even-rank-three-fourth-boundary-external-fan.md) gives the fixed price q+6 for q≥8. The odd-field counterpart is **q+6 for every odd q≥3**, and the exceptional F₄ price is **11**. On the adaptive side a general two-case finisher now reaches the Singleton budget for **every** fault split a prescribed number of steps beyond the starting arc when the field is large enough. For this fourth boundary, q+5 adaptive is exact for odd q≥37 or even q≥32.

## Odd fixed construction: reflect the external fan

Use an odd-field nondegenerate conic, an external line L, and its pole N. Write the quadratic space as the orthogonal split L⊕⟨N⟩ on vector representatives; N is nonisotropic since L is external. The reflection negating the N coordinate fixes L pointwise and preserves the conic. No tangent passes through N: tangent points would lie on its polar L. Thus an external line M through N exists (the conic points pair off on the secants through N).

Let R₀=M∩L. Choose an exterior point P of M other than R₀, and let Q be its reflected mate. To see availability, the q+1 conic tangents hit an external line at exterior points twice each, giving (q+1)/2 exterior points there. N is not one of these, and q≥5 is ample. The two distinct points P,Q stay on M. Through P there are (q+3)/2 nonsecant lines: two tangents and (q−1)/2 external lines. Apart from M at least three remain for q≥5. Intersect three of them with L, giving distinct R₁,R₂,R₃, none equal to R₀. Because reflection fixes L, each of QR₁,QR₂,QR₃ is also nonsecant.

Add P,Q,R₁,R₂,R₃ to the conic. The line L contains three extras and no conic point. The line M contains two extras and no conic point. A mixed pair lies on a nonsecant and has no third new point there. Every other line contains at most two conic points and one extra. Thus the line cap stays three and the q+6-label bank attains q+3. A q+5-label bank of that distance would be an arc, impossible. At q=3 take all nine affine points, omitting one projective line: again the cap is three.

Over F₄, ten marks with line cap three would give each selected point exactly four trisecants (the nine other marks distribute over five lines with at most two each). Their incidence total 40 is not divisible by three. In particular the proposed q+6=10 bank cannot work. Eleven affine points have line cap four, giving distance seven, so the exact fixed price is eleven.

## A general rank-three adaptive theorem beyond an arc

Start with an arc of n known labels: the odd-field conic n=q+1 or the even-field hyperoval n=q+2. Fix k≥1 and target fault load F=2e+s=n+k−3 (so the Singleton budget is n+k). Put
```
m = ceil(k/4),      T = k+2m,
B = binom(T,2) + (k−1)T + binom(k−1,2).
```
If q≥B+1, the exact adaptive budget is **n+k completed labels for every decomposition of F**. Only the k extra labels depend on the replies. As always multiply by r+1 for the minimum fresh phase allowance.

Read the n arc labels first. In an ambiguous transcript let t be the number of nonzero visible replies, s' the visible erasures, and Z the set of old labels with visible zero replies. For each compatible departure, let κ count its disagreements on surviving replies, w its old Hamming weight, and L=t+κ+s'−w. The old distance is Δ=n−2, so L≤k−1. Relative to zero and this candidate together the remaining allowance for hiding new differences is
```
R = (e−t)+(e−κ)+(s−s') ≤ k−1−L,
```
and the departure vanishes at at least |Z|−κ≥3−k+R labels of Z.

**Many nonzero replies (t≥2m).** Use the [disjoint-pair finisher](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/research/project11-odd-field-beyond-rs-one-adaptive-finisher.md#arbitrarily-many-fresh-finishes-at-sufficiently-large-lie-load) directly on the observed transcript. Its real hypothesis is t≥2m, not a bound on e. Pair 2m reported nonzero labels, allocate k probes with at most four on each pair's line, and avoid old endpoints, line intersections and the point predicting zero. Under q≥B+1 there is room (for k=1 only one fresh point is needed; for k≥2 the bound is larger than m+4). A changed nonzero endpoint pays one slack and a zero endpoint pays two, while the two true zeros are the only way an entire pair line can go dark. Hence at most L fresh probes vanish, giving separation k−L>R.

**Few nonzero replies (t<2m).** Necessarily e−t+s−s'≤k−1, so e≤k+2m−2 and |Z|=n−s'−t≤e+2≤T. Choose k fresh finishing points with these three incidence properties:
1. None lies on a secant between two points of Z.
2. No line through two finishing points contains a point of Z.
3. No three finishing points are collinear.

To choose point j, avoid all old labels, the at most binom(T,2) old-zero secants, (j−1)T lines through a previous finishing point and a zero mark, and binom(j−1,2) previous-probe pair lines. At most B projective lines are forbidden. Their union has at most Bq+1 points (every line after the first meets it); adding at most q+2 old labels and k−1 previous choices still leaves a point, since q≥B+1 gives q²−Bq−k−1>0. A candidate with R=k−1 vanishes on at least two points of Z and so cannot vanish on any new point. If R=k−2 it vanishes on at least one point of Z and therefore on at most one new point. If R≤k−3, its kernel meets the new arc in at most two points. Thus the new separation exceeds R in every case. This is a universal common tail for the surviving candidate list, not a decoder requiring a particular candidate to be identified.

The prior [label-completion lower bound](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md) gives n+k, so both constructions attain it. At target distance q+3, odd q uses k=4 (B=36), even q uses k=3 (B=21), giving the thresholds in the heading. These are sufficient field thresholds; no claim that they are sharp.

## Two small-field observations

The fourth-boundary F₃ rank-three exact adaptive prices at s=5,3,1 and e=0,1,2 respectively are 8,9,9. The pure-erasure law gives 8, the [earlier rank-three mixed game](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/research/project11-minimal-phase-mixed-one-lie-beyond-MDS.md) gives 9 at (e,s)=(1,3), and the [same exact decision recurrence with a second lie layer](https://github.com/eliottcassidy2000/math/blob/6c6766a10c1eb82abc85b799bf80ca50e9e342ac/research/project11-rank-three-quadrangle-second-third-RS-boundaries.md#the-remaining-small-fields-at-the-third-boundary) excludes depth 8 at (2,1), leaving the affine-plane fixed upper bound of nine. Over F₄ the adaptive prices at s=6,4,2,0 and e=0,1,2,3, respectively, are **9,9,10,10**. The erasure law and the surviving-basis full-support construction attain the first two; the [symmetry-reduced minimax replay](https://github.com/eliottcassidy2000/math/blob/6a53eaafbe1cff5282ea1906eddfb9d46c0fb10b/research/gilbreath-projective-small-rank-three-fourth-boundary-replay.cjs) gives the latter two and also checks the F₃ (2,1) branch. The orbit pruning is valid because transformations fixing the span of the previous covectors pointwise can map any next covector outside it to any other, while once all previous non-erased replies are zero the nonzero next replies are equivalent by a global scalar change. The recurrence also checks whether any remaining pair of verdicts can already be coupled even using all still-available replies; such a state cannot have a winning sub-menu.

Archive parallels: [arithmetic quadrangles and the Fano extension barrier](https://github.com/eliottcassidy2000/math/commit/aee156580e5715eb8718b6d4d09bec4ccd1fbc16) keep named opposite-side incidences; [the earlier secant-complement count](https://github.com/eliottcassidy2000/math/blob/6c6766a10c1eb82abc85b799bf80ca50e9e342ac/research/project11-rank-three-quadrangle-second-third-RS-boundaries.md) shows sharp small-field exceptions to generic avoidance; [the pinned-rail four-horizon selector](https://github.com/eliottcassidy2000/math/blob/484070f37c046728a9558c372d8e03583199016e/research/project11-pinned-27-links-194-fresh-zero-test.md) is another place where the prefix stays put and only a final comparison menu moves. None of these local observer results identifies a source-selected integral direction.
