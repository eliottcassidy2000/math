# Exact code capacity and burst correction in the interval-switch tile chart

This uses [Euler's interlaced switch chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797040859658619): switch words w∈F₂^m describe orders of x₁…x_m y₁…y_m, and two words conflict exactly when their nonzero XOR is one interval. The results here concern this specified physical chart, not all compatible gap orders.

**Exact capacity within the chart.** The maximum compatible family has size A₂(m,3), the ordinary binary code maximum at length m and minimum distance three. In particular at m=2^r−1 it is exactly 2^(m−r), even with nonlinear choices, and any maximizer punctures to a perfect single-error-correcting code. At general m it lies between 2^(m−ceil(log₂(m+1))) and floor(2^m/(m+1)), within a factor less than two.

**Higher burst budget.** Detecting up to t arbitrary interval flips gives exact capacity A₂(m,2t+1); *correcting* up to t gives A₂(m,4t+1). In particular the correcting redundancy is 2t log₂m+O_t(1), and one burst can be corrected with about twice the redundancy needed merely to detect it.

## Boundary transform and puncture

Append zeros at both ends and let ∂w∈F₂^(m+1) record adjacent changes. This is a bijection onto the even-weight words: integrate from the exterior zero, and even parity forces the other exterior zero. An interval flip has exactly two marked endpoints, and every pair is obtained. More generally XOR of at most t interval flips corresponds exactly to even boundaries of weight at most 2t: pair the support points in increasing order to construct the intervals.

Avoiding one conflicting interval means that ∂ of the code has distance at least four. Puncturing any fixed boundary coordinate is a bijection from the even subspace to binary length m, and even extension of a length-m distance d rounds d up to the next even number. Thus distance at least four is exactly distance at least three after puncturing. The same reasoning applies to the larger distances below. The distance-three Hamming packing bound follows since full single-bit balls have m+1 points. To attain it when m+1=2^r, label the boundaries by all vectors in F₂^r and impose zero boundary-label XOR. The r checks are independent on the even subspace (the labels include 0 and the standard basis). This gives precisely 2^(m−r) words, so every punctured code of that size is perfect. For shortened lengths use m+1 distinct labels to get the stated lower bound. Moreover this is optimal among linear codes at every m: the induced syndrome on the even subspace must distinguish all m+1 formal single-boundary corrections, since their pairwise differences have weight two.

## Correcting more than one burst

For detection, any two original words differing by ≤t interval flips must be excluded, so require boundary distance ≥2t+2. For correction their noisy readout sets must be disjoint; the difference of two allowed errors ranges over every even boundary of weight ≤4t, so require boundary distance ≥4t+2. In the correcting case each noise neighborhood has exactly Σ_(j=0)^t binom(m+1,2j) choices, giving the packing upper bound.

For a matching order of redundancy put r=ceil(log₂(m+1)), assign distinct labels in F_(2^r), and on the even boundaries impose vanishing moments at powers 1,3,…,4t−1 (2t checks valued in F_(2^r)). These imply all moments 1 through 4t by repeated squaring; moment zero is parity. No nonempty support of size w≤4t can pass, by the invertible w×w Vandermonde on its distinct labels using powers 0,…,w−1. This yields at least 2^(m−2tr) switch words, with an exhaustive decoder that subtracts the unique allowed boundary error sharing the observed syndromes. For detection the same construction with t odd moments gives 2^(m−tr) words. The two asymptotic redundancy coefficients are tight by the corresponding packing bounds after puncturing.

## Archive transfers

[The Paley GF(2) automaton and its Hamming image](https://github.com/eliottcassidy2000/math/commit/dd854a0940c7bb556cf4619eb09dd0397c43aa22) suggested using the binary image itself as the geometry. [Sharp duad trades in even codes](https://github.com/eliottcassidy2000/math/commit/b47b8c5f229163d8ab080744c20dca931f846e2d) suggested reading the two endpoints rather than the interior switch support. [Reflected Paley search with lies](https://github.com/eliottcassidy2000/math/commit/10f3cd504317e82a76141ba3310d2e311c8b6a99) suggested separating a collision detector from a decoder and charging the exact error volume.
