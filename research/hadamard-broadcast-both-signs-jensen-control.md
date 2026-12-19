# A single strict-concavity principle for either sign of binary broadcast

The [negative-channel Jensen argument](./hadamard-negative-broadcast-constant-control-is-optimal.md) also works for increasing kernels. For any positive 2-by-2 kernel with nonzero determinant, let φ be its projective log-odds map, r=|φ'|, H=log r, and g=x−φ(x). Since r≤ρ<1, g is always increasing. Then **J=H∘g^{-1} is strictly concave for both correlation signs.**

After translating x to the peak of r, write r=A/(B+C cosh x), with A>0, B>A, C>0 (A is the absolute determinant, B the sum of the two diagonal cross products, and C twice their geometric mean). Put σ=sign(det K), so g'=1−σr. The numerator of J'' is
```
H''(1−σr)+σr(H')².
```
For σ=−1 both terms are nonpositive and the first is strictly negative. For σ=+1, multiply by (B+C cosh x)³/C and put u=cosh x:
```
−(Bu+C)(B+Cu−A)+AC(u²−1)
 = −C(B−A)u² − [B(B−A)+C²]u − BC < 0.
```
This supplies the positive case without using the physical interval dichotomy.

For any fixed compact interval I of permitted side fields, either sign therefore has one optimal constant control in the periodic relaxation. Its value is g(x_peak) clipped to I; invert g and apply r to obtain the base. The proof does not require the interval to be the full physical one. It applies unchanged to an externally restricted interval, whenever the limiting side fields in that interval can be independently approximated by actual side subtrees. The finite-word boundary receipt is the same telescoping term as in the negative proof.

There is also a stability statement. On any bounded state interval, continuity and strict negativity give J''≤−c with c>0 in g-coordinates. Hence a periodic schedule loses at least (c/2) times the variance of g(x) relative to the constant optimum, plus any loss from its mean control failing to be the clipped optimizer. For finite words the same variance penalty holds up to O(1/N) on mean reward. Thus long nearly optimal schedules cannot oscillate among well-separated fields on a positive fraction of levels. This is about worst-history rate optimization, not likelihood or typical sampling.
