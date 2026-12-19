# Primitive half-disks give an explicit second-order global upper constant

The [leading projective product growth](./absolute-shtuka-projective-twelve-locked-extension-and-growth.md) and [Euler's exact balanced local coefficient](./absolute-shtuka-balanced-local-product-second-order-constant.md) leave an archimedean interval to price. For M_N the unrestricted minimum product of pair determinants of distinct primitive integral projective directions,
```
limsup_N [(2/N²) log M_N − log N] ≤ log(π/6) − 1.
```
This is the exact second-order coefficient of an explicit half-disk family, not an asserted exact coefficient for M_N. With the local lower bound, it puts the liminf and limsup between −3/2+ζ′(2)/ζ(2) and log(π/6)−1, respectively (approximately −2.0700 and −1.6470).

## Scale and angular integral

Take all primitive positive-half-plane lattice points with Euclidean norm ≤R (use the open upper half-plane; the horizontal ray is immaterial). Distinct points give distinct rational projective directions, because they are primitive and only one sign is used. There are
```
N_R ~ πR²/(2ζ(2)) = 3R²/π,
```
and the normalized points u/R become uniform in the unit half-disk. For any fixed Jordan-measurable subregion, Möbius inversion for coprimality gives its area divided by ζ(2) as the leading density. To justify passage to the infinite sum, for d≤R the nonzero lattice count at scale R/d in the containing disk is O((R/d)²), so the d-tail is dominated by Σ1/d². This proves the distribution as well as the total count. Adding or removing o(R²) points does not change the normalized empirical limit.

For two independent points X,Y uniform on that half-disk, write their independent angles θ,φ uniform on (0,π) and radii r,s with density 2r. Then
```
E log|det(X,Y)| = E log r + E log s + E log|sin(θ−φ)|
                 = −1 − log 2.
```
The radial terms are −1/2 each. Periodicity of log|sin| gives the angular mean −log 2 (equivalently integrate the double-angle identity). Combining this with log R² = log N_R + log(π/3)+o(1) gives the constant log(π/6)−1.

## The near-parallel logarithmic tail does not change the constant

For an old nonzero vector u of norm r, the condition |det(u,v)|≤δR² restricts v to a strip of half-width δR²/r. Counting unit squares centered at lattice points in that strip and the disk gives O(R(δR²/r+1)) possible v. Also Σ_(0<|u|≤R)1/|u|=O(R) by integer-width annuli. Thus among primitive half-disk directions the number of ordered *distinct* pairs with normalized determinant ≤δ is
```
O(δR⁴ + R³).
```
A nonzero integral determinant is at least 1, so normalized distinct determinants are ≥R⁻². Integrating the normalized strip bound over δ=e^(−s), from s=L to 2log R, yields O(e^(−L)+(log R)/R). The empirical logarithmic tails are uniformly negligible after taking L large. The same holds for any subset of size asymptotic to N_R, because its count is bounded by the whole disk count. Hence the normalized logarithmic pair mean converges to the continuous integral, not merely an upper bound obtained by discarding close pairs.

For general integer N take the first radius with at least N primitive points and retain any N of them. Here N~3R²/π and the discarded points are o(N): this follows from the density law and the bound on a single unit-width circumference band. The weak limit and logarithmic estimate are unchanged. Summing over unordered pairs proves the coefficient for this family and the limsup for M_N.

The [ordinary Gauss chord-wedge count](./fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md) has an axis and diagonal correction, whereas the present half-disk uses primitive directions and a singular pair energy. The [all-prime eleven-column optimum](./absolute-shtuka-projective-prefix-exact-eleven-global-product.md) is a finite exact determinant result, not a justification for assuming this continuum frame is optimal. The [rank-two projective prefix trees](./absolute-shtuka-rank-two-minor-valuation-ferrers-tree.md) price one prime at a time; the strip estimate instead controls the real near-parallel seam. No arithmetic height conjecture follows.
