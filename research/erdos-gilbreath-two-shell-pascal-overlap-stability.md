# Overlap slows the growth of error in a Gilbreath two-shell chart

The [protected upper-shell theorem](gauss-gilbreath-protected-upper-cap-shell.md) removes high values when a cone sees an interior mark. Here we consider the complementary situation of a seed tape close to the two extrema, and propagate a quantitative two-sided estimate without reading any interior comparisons. The gain over an independent-cell bound comes from cancelling the common middle error across two overlapping folds.

Suppose 0≤a_j≤C and choose binary labels b_j with |a_j−C b_j|≤ε. Evolve the exact a tape by absolute differences, and the label tape by adjacent XOR. At depth r write H_r for the bound in units ε on the deficit C−a at label 1, and L_r for a at label 0. The following bounds hold:
```
H_0=1, H_1=2, H_2=3;     H_r=H_(r−1)+H_(r−3) for r≥3.
L_0=L_1=1;              L_r=H_(r−2) for r≥2.
```
For the result through depth R it suffices that ε H_R≤C. If ε H_R<C/2 the two physical ranges are disjoint through depth R, and the nearest-extremum label of every cell is exactly its Pascal/XOR label. The upper sequence begins 1,2,3,4,6,9,13,19,28. Its exponential rate is the positive root of x³=x²+1 (about 1.466), improving both the naive 2^r bound and the golden-ratio rate of a one-step independent-cell estimate. These are upper bounds, not a claimed optimal growth rate.

## Proof

At a same-label fold the physical error is the absolute difference of the two old errors. At a mixed-label fold it is their sum, now a deficit at the upper extremum. The latter statement is valid whenever the physical upper parent is at least the lower one, which holds if their combined error bound is ≤C. Ignoring overlaps would therefore give L_(r+1)≤max(L_r,H_r) and H_(r+1)≤L_r+H_r, explaining the golden-ratio bound.

Instead look at three adjacent cells at depth r and form their two-step apex. The apex label is the XOR of the two **outer** labels. If that label is zero the endpoints have the same label. When the middle label is also the same, both fold levels take absolute differences of errors and neither exceeds max(L_r,H_r). When the middle label is opposite, both immediate children have upper label and deficits e₀+e₁ and e₁+e₂. Their absolute difference is |e₀−e₂|, so the middle error cancels exactly. Hence L_(r+2)≤max(L_r,H_r)=H_r. Combining this with the usual one-step upper-class bound gives the displayed recurrence. The asserted condition on C ensures every required mixed comparison has the correct weak order, since the largest mixed error bound used is ε H_R.

A finite replay took ε=1 and C=1024 and checked all 349,520 words of lengths 2 through 9 over {0,1,1023,1024}. The largest absolute apex errors at depths 1…8 were 2,3,4,6,8,11,15,21. For example at depth 4 the word (1024,1,1023,1024,0) has upper label and actual apex 1018, attaining the upper bound there.

This is an error-growth estimate from one marked source tape, in the spirit of the [joint arithmetic-tensor residue/height comparison](erdos-gilbreath-anchored-tensor-ray-joint-residue-height-threshold.md): treating the shared middle coordinate as two independent errors loses the exact cancellation. It does not establish that actual prime gaps provide wide two-shell collars or that their entering heights obey the needed cap.
