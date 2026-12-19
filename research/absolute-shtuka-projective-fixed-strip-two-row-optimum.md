# Two-row primitive frames cannot beat the half-disk

A frame here is a set of N distinct primitive integral projective directions. Its cost is the product P of the absolute pair determinants. This is the rank-two determinant stress test, not the source height axiom. The [half-disk coefficient](./absolute-shtuka-projective-primitive-disk-second-order-upper.md) is log(π/6)−1. Following the [continuum bound](https://github.com/eliottcassidy2000/math/blob/b376294ab464faff98a6c11f0321ce984466840a/research/absolute-shtuka-projective-continuum-disk-optimality.md), a separate possibility is that norm escapes through thin integer frames, so the limiting measure is not an area density. This note handles one such escape and gives an exact variational reduction for every fixed strip width.

**Theorem.** If a unimodular chart puts the frame at heights |y|≤2, the optimal limit of 2 log(P)/N²−log N is
```
−3/2 + (2/3)log 2 − (1/2)log 3 = −1.587208023960758…
```
The optimum has asymptotically 2/3 of its directions in the first positive row and 1/3 in the second. No bound on horizontal spread is required. Thus this entire thin sector costs strictly more than the half-disk (about 0.05982 per ordered pair in normalized log cost).

## Exact variational reduction for any fixed width H

Take the representative (x,h) with h>0, and write u=x/(hN). The possible row at h=0 has one point; for the lower bound discard it, since every determinant is an integer of absolute value ≥1. This changes the lower bound after normalization by O(log N/N). Each row h has φ(h) admissible sites per period of length 1/N in u. Put mass 1/N from each site into a distinct subinterval in its own period, at density φ(h). This moves every point by ≤1/N and yields a row density with integral α_h=n_h/N and cap φ(h).

For distinct sites in the strip, scaled slopes are at least 1/(N·lcm(1,…,H)) apart. The energy of the smeared slope measures differs from the normalized sum of log|u−v| over distinct pairs by O_H(log N/N), uniformly in the horizontal locations: for separations ≥4/N the change is O(1/(N|u−v|)); sum using the fixed minimum spacing. For separations <4/N there are O_H(N) pairs, each with O_H(1) error after subtracting −log N and rescaling. Same-cell contributions total O_H(log N/N). The determinant is N·h·j·|u−v| for rows h,j, so the normalized cost differs from the smeared log-distance energy plus 2Σα_h log h by only O_H(log N/N).

For every distance t, symmetric decreasing rearrangement of all row densities increases the mass |u−v|≤t, pair by pair; this is the one-dimensional rearrangement inequality with the even decreasing interval kernel (see [Paouris–Pivovarov, §3](https://arxiv.org/abs/1607.00519)). Convolution of a symmetric decreasing row with that interval is symmetric decreasing. Thus after rearrangement, replacing each row in turn by the centered interval saturated to its density cap increases these masses again, including its self-pair term by replacing one copy at a time. Truncated log-distance expectations obey the reversed inequality, and the finite-support continuous integrals converge at both ends. Centered blocks of admissible sites realize the saturated intervals as N→∞, uniformly up to the same smearing error and negligible boundary lengths. Hence the limiting minimum at fixed width is exactly the minimum over probability vectors α of
```
2 Σ_h α_h log h + Σ_{h,j} α_h α_j J(α_h/φ(h), α_j/φ(j)),
J(a,b) = 2[F((a+b)/2)−F((a−b)/2)]/(ab),
F(z) = (z²/2)log|z|−3z²/4,   F(0)=0.
```
Here J averages log-distance between independent uniform samples in centered intervals of lengths a,b. A zero-mass term is interpreted as zero. The simplex objective extends continuously to its boundary by the displayed formula.

## Width two closes analytically

Both φ(1) and φ(2) equal 1. Put t=α₂, a=1−t. The objective becomes
```
E(t)= 2t log 2 + a²(log a−3/2) + t²(log t−3/2)
      + 4[F(1/2)−F(1/2−t)].
```
Its derivative is continuous at 1/2; away from there, E″(t)=2 log(t(1−t)/(1/2−t)²). The derivative decreases up to (1−1/√2)/2, increases through the middle interval, then decreases beyond (1+1/√2)/2. The values E′(0+)=0, E′(1/3)=0, E′(1−)=4 log 2 show that t=1/3 is the unique minimum. Substitution gives the claimed constant. A direct pair sum on centered blocks for N=90,300,900,2400 gives −1.56700049, −1.58110542, −1.58516902, −1.58644273 respectively; these are checks, not the proof.

In tournament language the real slope order alone keeps every frame transitive and misses the whole effect. The row mark multiplies incident edges by h·j, but also changes the density of admissible positions by φ(h). Both are required to price the same marked chart. The fixed-width formula still leaves the general escaping regime and the arithmetic gluing problem open.
