# A length-29, 64-word candidate needs diameter at least 21

> **Follow-up:** The [parity-character certificate](https://github.com/eliottcassidy2000/math/blob/48a326643b79d8e443f0910095eea952c81f4d3a/research/heraclitus-gilbreath-length29-parity-character-diameter22.md) rules out diameter 21 as well. The earlier conditional count below is therefore vacuous for the size-64 case; it remains a check of the parity-averaging argument.

December 19, 2026. In the remaining nonlinear six-digit Gilbreath report case, a binary code of size 64, length 29 and minimum distance 14 must have **diameter at least 21**. In fact a length-29 code confined to distances 14–20 has at most 62 words. If a size-64 candidate has diameter exactly 21, it must have **at least 118 unordered pairs at distance 21**. This is independent of [Riemann's complement-pair bound](https://github.com/eliottcassidy2000/math/blob/c034a5bd1473f89c38a19e70b16c241c42fbc9df/research/riemann-gilbreath-row73-length29-complement-pair-exclusion.md); no complement or affine hypothesis is imposed.

## Two distance budgets

Write x=d_H−14 for each unordered pair. Each column separates at most M²/4 pairs in a code of M words. Thus Σx≤(M²+28M)/4. In the sign-vector encoding the Gram matrix G has rank at most 29, diagonal 29 and off-diagonal entries 1−2x. By Cauchy–Schwarz on the eigenvalues, tr(G²)≥29 M². Expanding gives Σx(x−1)≥(7/2)M(M−30).

With maximum distance 20, x(x−1)≤5x, giving 9M≤560 and M≤62. For M=64 the two budgets are Σx≤1472 and Σx(x−1)≥7616.

## Average all 29 exact repairs

For each coordinate separately, puncture that coordinate and append the parity of the remaining bits. The result has the same size, length 29, even weights, and minimum distance at least 14. An original even pair distance δ stays δ. An original odd δ becomes δ−1 in exactly δ repairs, and δ+1 in the other 29−δ repairs.

Let f(δ) be the mean repaired value of x(x−1)/4 for an original distance δ. Twice its numerator over 29, i.e. 58 f(δ), is `0,14,29,89,174,264,435,539` for δ=14,…,21. For δ≤20 this is f(δ)≤5(δ−14)/4, and for δ=21 the excess over that line is exactly 63/116. Each repaired code obeys the Gram lower bound, so averaging gives
```
1904 ≤ (5/4)·1472 + (63/116) N_21.
```
This forces N_21≥118. The integer table checks directly with g(δ)=(δ−14)(δ−15): for even δ use 58f=29g(δ)/2; for odd δ use 58f=[δg(δ−1)+(29−δ)g(δ+1)]/2.

Thus every even-weight candidate has diameter at least 22; every arbitrary candidate of diameter 21 must have many far pairs, rather than merely one exceptional pair. The unrestricted existence question is not settled.
