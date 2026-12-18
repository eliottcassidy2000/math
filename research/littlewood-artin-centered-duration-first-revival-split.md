# Centering the spare time improves the first-revival duration split

The [first-revival boundary](https://github.com/eliottcassidy2000/math/blob/bac7acbf5b4409dce138f8f7513beb168b42ad24/research/positive-artin-clock-first-revival-boundary-and-duration-split.md) gives the best single fair-corner duration h=2π/(δ+Ω) when Tδ<=π and h<T. Its uncentered two-duration lottery beats that duration for three ports when Ω>2δ. Redistributing the otherwise unused duration equally across all ports strictly improves the split range, without changing the horizon.

For r>=3 ports set A=r−1 and α=hδ. Choose duration s=h−ε or h+ε equally. Choose one of the r ports uniformly, place time s there, and place time (T−s)/r on **every** port, including the reference and the selected port. Barycentric times are nonnegative and sum to T, so the two input clocks still fit the same horizon. When s is fixed the common allocation contributes only a scalar phase, leaving the same modulus as the fair corner. With a mixture, that scalar must be kept: it is what centers the duration perturbation.

On any one-outlier tuple of gap v, after removing a global phase the modulus is
```
1/r * | A cos(εv/r) + exp(ihv) cos(A εv/r) | .
```
This is independent of which port is the outlier or where the reference lies (up to complex conjugation). To see the centering, the outlier port receives (T−s)/r usually, and (T−s)/r+s when it is selected. The two slopes in s are −1/r and A/r. Average those two exponentials over s=h±ε.

Put z=εv/r. The quadratic coefficient of the squared unnormalized modulus is
```
−A [2A+(1+A²)cos(hv)] .
```
Both endpoint cosines equal cos α. Hence for sufficiently small nonzero ε the simultaneous endpoint improvement occurs whenever **cos α > −2A/(1+A²)**. The sign persists on open endpoint neighborhoods by continuity. The interior gap interval was uniformly below the old maximum. Tuples other than a single outlier have at least r nonzero gaps and a strict margin in the exact squared-chord sum at ε=0; compactness and uniform continuity preserve this margin for small ε. Therefore the improvement is uniform over the whole tested band.

At the equality cosine, the next coefficient of the squared unnormalized modulus is A²(A²−1)²/[6(1+A²)] times z^4. It is positive for r>=3, as is the quadratic coefficient when the inequality is reversed. Thus the strict threshold is exact for *infinitesimal centered symmetric splits of that single duration*, not necessarily for other clock laws.

For r=3 the new sufficient cutoff is
```
Ω/δ > 2π/arccos(−4/5) − 1 = 1.515194...
```
instead of Ω/δ>2 for the earlier uncentered split. For instance Ω/δ=7/4 and any T strictly above 2π/(δ+Ω) with Tδ<=π already gives an improvement. This is a comparison of positive finite clocks; the full band minimax and arithmetic divisor location remain open.
