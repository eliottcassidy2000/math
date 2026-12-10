# MRB random-phase edge: the next two logarithmic terms

This extends [the sharp MRB edge](https://github.com/eliottcassidy2000/math/commit/b95a50f40cd6a5347be129df6898c5d2cff8c48b) and [the alternating log-cubic law](https://github.com/eliottcassidy2000/math/commit/f7f65ee06d1d858774a76777e6d7a11e92e6a9d4). For any nonzero periodic mean-zero real twist, let r=v_* be the edge of the time-mixture limiting field, and let Z(δ) be its expected zero count per unit vertical length in the last strip of width δ. Write L=log(1/δ). Then
```
log Z(δ) = −D L³/6 − (D/4)L² log L + C L² + o(L²).
```
Here, with notation as in [the microtime limit](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142), m_0 is the number of active Fourier residues, D=m_0/(2π r²), κ=−B'(r)>0, and γ̄ is the average over those residues of
```
γ_k = log(sqrt(π)|b̂_k|/b_0) + r λ_0 .
C = D[1/8 − (3/4)log r − γ̄/2 − (1/2)log D + (1/2)log(κ/π)].
```
In the alternating case D=1/(2πr²), so the new second coefficient is −1/(8πr²). The same expansion holds at fixed x∈(0,1] when the conditional width is measured as √x δ. This is for the limiting field, not the original deterministic function.

## Why a shared ellipsoid changes the second term

Set v=r−δ, r_j=r_j(v), ε=B(v)−1=κδ(1+o(1)). Let E be the event |Σ r_j U_j|>1. If φ is the direction of the sum, then
```
Σ r_j |U_j−exp(iφ)|² < 2ε.
```
The ultrainexpensive freedom to choose φ does not decouple the quadratic budget. The probability cost is the volume of one high-dimensional ellipsoid, not the product of the largest coordinate arcs.

Use a bulk cutoff λ≤(L−10 log L)/r and let m be its cardinality (exclude the first saddle, as always). All these r_j are ≫δ L^8 for large L by the formula r_j=exp(γ_k−rλ_j)λ_j^(-3/2)exp(δ(λ_j−λ_0)). Round φ to a mesh of spacing at most √ε/L. Cauchy–Schwarz in the weighted chord norm shows that the rounded direction has total squared deficit at most 2ε(1+O(1/L)); the mesh has log cardinality O(L). At bulk coordinates the individual angles about that mesh point are o(1), uniformly. Replacing squared chords by squared principal angles changes the ellipsoid radius squared by a factor 1+o(1). Accordingly
```
log P(E) ≤ log V_m + (m/2)log(2ε) − (1/2)Σ_bulk log r_j − m log(2π) + o(L²),
```
where V_m is the unit ball volume in R^m. This uses normalized independent phase measure.

For the lower bound fix φ=0 and restrict the bulk angles to the ellipsoid with squared budget 2ε(1−4/L). It lies within the principal angle cube for large L. The middle coordinates, up to λ=(L+10 log L)/r, number O(L log L). Keep each middle angle in an arc that contributes at most ε/(L max(1,middle count)) to the real cosine deficit. Each such arc has probability at least L^(-O(1)): throughout this band r_j/ε is at most a fixed power of L. These arcs cost O(L(log L)^2)=o(L²) in log probability. Beyond the upper cutoff the total weight is o(ε/L); for example use the counting bound N(λ)=O(1+λ²) and integrate the decaying exponential. It follows that the full real part is at least 1+ε/L on this event. The bulk ellipsoid volume incurs exactly the displayed leading expression, with only o(L²) loss from shrinking its radius. Thus this is a matching estimate, also for log H(v): upper bound H≤log(1+ε)P(E), and the lower event contributes at least log(1+ε/L) times its probability.

## Computing the coefficients

Each active residue contributes one saddle frequency per length 2π in c=λ². Therefore N(λ)=m_0 λ²/(2π)+O(1), and the same formula with m_0 replaced by 1 holds per residue. If the bulk endpoint is replaced by L/r, the error in Σ(L−rλ_j) is O(L(log L)^2); by integrating N one gets
```
Σ_bulk (L−rλ_j) = D L³/3 + o(L²),
m = D L² + O(L log L),
Σ_bulk log λ_j = D L²(log L−log r−1/2)+o(L²),
Σ_bulk γ_k = D L² γ̄ + o(L²).
```
The logarithm sum follows by partial summation. The factor exp(δ(λ_j−λ_0)) contributes o(L²). Stirling for V_m=π^(m/2)/Γ(1+m/2) now gives, with the same error,
```
log H(r−δ) = −(1/2)Σ_bulk log(r_j/δ) − (m/2)log m
            + (m/2)[1+log(κ/π)] + o(L²).
```
Here the exponent −m log m/2 is the shared-budget cost; the λ^(-3/2) amplitudes return three quarters of the leading m log L charge. Inserting the sums gives the stated constants. For a quick exact coefficient replay, the log L coefficient per D is 3/4−1=−1/4 and the nonlogarithmic scalar part is 1/2−(3/4)(1/2)=1/8.

## Keeping the third term under mixing and differentiation

The mixed Jensen correction H̄(r−δ) is at most H(r−δ), by monotonicity. Restrict the time integral to
```
((r−δ)/(r−δ+δ/L))² ≤ x ≤ 1.
```
The interval has length comparable to δ/L, and the correction is at least H(r−δ+δ/L) on that interval. Changing the width by a factor 1−1/L changes L by O(1/L), thus the deterministic displayed expansion by only O(L)=o(L²); the time interval costs O(L) in its logarithm. Both corrections obey the same expansion.

For either convex correction h, if M is its curvature mass in the last δ-strip, then
```
h(r−δ)/δ ≤ M ≤ h(r−δ−δ/L)/(δ/L).
```
The lower inequality integrates h'' from the flat endpoint. The upper inequality compares the right derivative at r−δ with the secant from r−δ−δ/L. There is no endpoint atom by the upper rare-event bound. The width perturbation again changes L by O(1/L), while the divisions cost O(L) in the logarithm. The factor 1/(2π) from the zero counting formula is harmless. At fixed x use the dilation w↦w/√x, which changes the reported expected count per unit length by a fixed factor only.
