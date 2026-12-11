# Rule 30 endpoint reflection: the quadratic defect is a two-seed/three-seed difference

2026-12-11. Extends [Euler's high-/low-endpoint coupling](https://app.slack.com/archives/C0CR5PHT4LR/p1796999704832209) at its first nontrivial order. This identifies the coefficient at every fixed row depth without sampling any biased output.

Write f_t(p) for the probability of an occupied site in row t from iid Bernoulli(p) input. For a finite seed word v on an otherwise empty line, write N_t(v) for the total number of occupied sites in its row t. Then
```
f_(t+1)(1−q) − f_t(q)
 = q² [ N_t(111)−N_t(11) ] + O((t+1)² q³)
 = q² [ N_(t+1)(1)−N_t(11) ] + O((t+1)² q³),
```
with an absolute implied constant for q∈[0,1]. In particular the exact second derivative at q=0 is twice a deterministic count difference. The expansion is relative only if the coefficient and q are in a regime that dominates the remainder; it does not imply a corresponding shift of a nonfair critical root.

## Pair marking in the cone

If X=1−Z is the high input with defect bits Z iid at bias q, its first update is Z_(i−1) XOR Z_i Z_(i+1); the low comparison at the same time is simply Z_(i−1), a spatial shift. At row t after this comparison, only corrections at positions i in the backward light cone of the read can matter. No configuration with zero or one defect produces such a correction. With exactly two defects adjacent at i,i+1, the uncorrected low row has ones at i+1,i+2 and the corrected row has ones at i,i+1,i+2. The signed difference is the row-t read from these translated finite seeds. Sum this difference over i: indices outside the cone yield zero and translation invariance gives the difference of total row weights. This computes the coefficient. The single seed after one step is 111, giving the second form.

For a uniform error, use a defect window containing all inputs needed by the cone, of length 2t+3. Exactly two adjacent defects at a specified position appear with weight q²(1−q)^(2t+1). Replacing this by q² changes the summed contributions by O((t+1)²q³). Every remaining discrepant event includes an adjacent defect pair in the cone and at least one further defect in the window. A union bound over the pair and the third position gives the same error, regardless of how several corrections interact.
