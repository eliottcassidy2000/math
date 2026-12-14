# Full drift-gap classification with off-circle roots allowed

The [wholly cyclotomic theorem](https://github.com/eliottcassidy2000/math/commit/47861716bd8ec1241cf6908d3905bfeb526c7ead) extends to every binary motif whose unit-circle roots are roots of unity. The other roots may be anywhere off the unit circle. Let h=B(1), let D be the product of *all* cyclotomic factors including their multiplicities, and put E=B/D and g=E(1). Let D_k be D with each multiplicity truncated to k. Then:
```
g ∤ m:                      excess Θ_B(1);
g | m, minimum drift j>0:   excess Θ_B(m^(-1/j));
minimum drift j=0:         excess exactly zero eventually.
```
Here j is the least k−1 with h | m·D_k(1). The last statement is along that congruence class; small nonnegative exceptions may remain.

**A global gap when the full quotient is nonintegral.** The Laurent inverse of E is absolutely summable and decays exponentially in both directions. In a periodic cover x with slack s=B*x−m≥0, let y=D*x. Then y−m/g=E^(-1)*s. The readout y is integral, so dist(m/g,Z) bounds its mean absolute deviation from below. The inverse norm times mean slack bounds it from above. When g ∤ m this gives a fixed positive lower bound on excess; the constant schedule ceil(m/h) gives the upper bound. Using the full D, not just the distinct factors, is crucial here.

**Long quiet windows forget off-circle modes.** In a run I of zero slack, the marks at its starts are between zero and m. Truncate x to those sites and set it to zero outside. Its defect B*x−m is uniformly O_B(m) and is zero throughout the run except within a fixed width of the end (depending on shift convention). Convolve with the exponential Laurent inverse of E. At sites a distance t from the ends,
```
|D*x−m/g| ≤ C_B m exp(−c_B t).
```
For g | m both sides inside the absolute value are integers, so after discarding O_B(log(m+2)) sites from each end, **D*x=m/g exactly**. On this inner window the signed polynomial-drift theorem applies to D at multiplicity m/g. Its divisibility test D(1) | (m/g)D_k(1) is precisely the asserted test. If j>0 the inner quiet length is O_B(m^(1/j)); the logarithmic boundary loss does not change the order. Thus the full cover still pays an integer slack unit every O_B(m^(1/j)) sites.

**The upper seam still works.** Take the cyclic inverse of D_(j+1) on periods N≡1 mod L as in the wholly cyclotomic construction. The quotient B/D_(j+1) is strictly positive on the nonnegative real axis, because both B and its cyclotomic divisor are. Its homogenization has positive endpoint values. The same fixed binomial polynomial makes the seam slack coefficientwise nonnegative and pays the one sum congruence. Only D_(j+1) is inverted, so the off-circle roots of B do not affect the O_B(N^j) lift bound. This gives the matching upper; at j=0 apply the exact counting construction with distinct factors.

For a concrete binary example, take (1+z)(1+z³)(1+z^d+z^(3d)) with d>4. The last factor has no unit-circle roots (three unit complex numbers summing to zero are the cube-root directions, which cannot have the required first/third-power relation). The factors have disjoint translated blocks, so h=12 and g=3. The gap is bounded away from zero when 3 does not divide m, decays as 1/m at m≡3 mod 6, and is zero at multiples of six. This is an exact distinction for sampling schedules, not for occurrence of prime contact patterns.
