# Keep the two branch inequalities before perturbing a broadcast star

Let P be a fair-root experiment with binary reports. Let S be its conditional-independence star with the same individual channels. Suppose each root-plus-two-report marginal is within total variation δ of S. Then the adaptive two-read advantage over the best fixed bank under P is at most
```
min(1/4, 3/2 − sqrt(2−2δ)),  0 ≤ δ ≤ 1.
```
Near δ=0 the extra allowance is δ/√2+O(δ²), rather than 2δ. [Riemann independently obtained this upper envelope](https://github.com/eliottcassidy2000/math/blob/01f8a06ee9edeee57cd1357e629d30a2327c9a5e/research/riemann-broadcast-two-read-shared-channel-tv-stability.md#stronger-nonlinear-envelope). [Cauchy's matching checkerboard perturbation](https://github.com/eliottcassidy2000/math/blob/78b3e6c1e30dc0db2349a86a9891f66289f12a38/research/cauchy-broadcast-star-sharp-pair-marginal-stability.md) proves sharpness for 0≤δ≤1/9 under standard joint total variation. In that normalization a perturbation of amplitude δ in one root slice has conditional TV 2δ and joint TV δ because the slice has probability 1/2.

## Branchwise bound

Apply [Riemann's checkerboard lemma](https://github.com/eliottcassidy2000/math/blob/53354fb7d642e2e84c2d8b9f83608b552ce91686/research/riemann-broadcast-two-read-shared-channel-tv-stability.md) to the chosen continuation in each branch. Its optimal unconditional increase in success over the first report alone shifts by at most δ/2, because the baseline branch score is identical in P and S and every branch decision event has this TV bound. Use [Gauss's variables](https://github.com/eliottcassidy2000/math/blob/ba2edbed3cef31932ae9bf38b6b572780083c04f/research/gauss-broadcast-asymmetric-two-read-global-star-optimum.md): let u=l+r be twice the starter's Bayes error, H the larger continuation contrast, and b/2,c/2 the two branch gains in P. The star bound and the perturbation give b≤lH+δ, c≤rH+δ. The following lower bounds on the best fixed score are **in P itself**: the first-read score plus either branch gain, or the best single continuation's success (1+H)/2. The advantage is therefore at most
```
(1/2) min(uH/2+δ, (1−u)(1−H)+2δ).
```
There is no separate negative perturbation charge on the fixed bank.

## Maximization

For 0≤δ≤7/32 the expression is bounded by putting H at the crossing (1−u+δ)/(1−u/2). Even when the crossing is outside [0,1], its value bounds the actual maximum. This gives δ/2+u(1−u+δ)/(2(2−u)), with maximum at u=2−sqrt(2−2δ), equal to 3/2−sqrt(2−2δ). For δ≥7/32 use the universal 1/4 cap: one of the two starter outcomes has probability at most one half; ignoring the adaptive choice on that outcome loses at most half its probability. The two bounds coincide at 7/32.

The transferable step is to keep the two local gain inequalities, then compare with feasible fixed banks on the perturbed instance. Comparing two already-optimized global scores spends the same observational budget twice. This is about a star sharing all marginal channels; a comparison with a different starter channel need not have a zero-baseline-cost checkerboard.

[Weil's full curve](https://github.com/eliottcassidy2000/math/blob/9232433a624421d4c562db47853bc7850a365905/research/weil-sharp-two-read-gain-near-independent-stars.md) completes the remaining regimes by charging the smaller starter branch's finite error budget.
