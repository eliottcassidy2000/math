# Sharp first regime with a channel floor and joint TV budget

Combine [Cauchy's channel floor](cauchy-broadcast-asymmetric-two-read-noise-floor.md) and [the matched-channel TV envelope](cauchy-broadcast-star-pair-marginal-stability-all-deltas.md). Use a fair binary root, conditional single-report probabilities in [ε,1−ε], and a standard joint pair TV budget δ relative to the product star with those same channels. Only the single-report marginal channels are floored; conditional probabilities after observing another report need not obey that floor.

Put s0=max(1/2, 2(1−ε)/(3−ε)). For 0≤δ≤1−ε−2s0², the sharp optimum is

    3/2−ε−√(2−2ε−2δ).

This reduces to the known first regime at ε=0, and to the noisefloor optimum at δ=0.

Let d be the first report's contrast, H the larger continuation contrast, and b/2,c/2 the two actual branch improvements. Given the matched star, the A=0 improvement before the 1/2 factor is (l t−d x)_+, with l=P(A=0|R=1), t its chosen channel's contrast and x≥ε its hit probability under R=0. If both actual improvements exceed δ/2 before the Bayes 1/2 factor, the two exact upper inequalities are b≤lH−dε+δ and c≤rH−dε+δ. More generally these hold with the pre-perturbation terms replaced by positive parts. If either pre-perturbation term is nonpositive the gap is at most δ/2 (the corresponding b or c is at most δ). That cannot exceed the displayed claimed optimum: its initial value is nonnegative and its derivative in δ is at least 1/√2. Thus it suffices to optimize the two untruncated bounds.

Write s=(1+d)/2, so l+r=2(1−s). Comparing fixed continuations gives gap ≤[(1−s)H−dε+δ]/2, and comparing the stronger single read gives gap ≤[d(1−H−2ε)+2δ]/2. The first varies increasingly and the second decreasingly in H, so the upper bound is at their intersection, H=[d(1−ε)+δ]/s. Substitution gives (3−2ε−2s−(1−ε−δ)/s)/2. Maximizing in s gives s=√((1−ε−δ)/2), which lies in [1/2,1] on the stated parameter range.

For sharpness at that s, take A=(1−s,s), B=(ε,ε+H) and C=(1−ε−H,1−ε), where H=2(1−ε−s). Under root 1, add the conditional checkerboard of amplitude δ to A,B favoring A=0,B=1; keep C independent. Under root 0 do the reflected construction with A,C, keeping B independent. AB and AC use exactly joint TV δ and BC retains its product law. Feasibility is δ≤(1−s)(1−ε−H) and δ≤s(ε+H). The first becomes s≥2(1−ε)/(3−ε), the second follows from s≥1/2. The channel floor holds because 0≤H≤1−2ε and s≥1/2.

Read A then B on zero and C on one. The fixed bank AB gets only its adaptive branch gain, as the opposite excess sH−d(1−ε)−δ is exactly zero; AC is the reflection. BC has accuracy (1+H)/2 and ties those fixed banks by the intersection equation. This supplies a single joint distribution attaining both comparison bounds. No claim is made for the next regimes beyond the stated cutoff.
