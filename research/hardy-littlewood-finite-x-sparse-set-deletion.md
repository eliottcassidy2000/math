# A finite-X deletion rule for moving exceptional sets in the twin carry square

The [weak endpoint theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/3436f6e366beb279f15fd1f2e1ededf4eb2dd6b9/abstract-concepts/hardy-littlewood-square-root-seam-sharp-weak-endpoint.md) bounds mass on measurable sets for each limiting density. It does not directly bound sets that move with X, since the actual [two-radix measure μ_X](https://github.com/eliottcassidy2000/abstract-structures/blob/8e9df419718eeb4ec95da3a256b9140de59b834b/abstract-concepts/hardy-littlewood-actual-twin-radix-limit-density.md) is atomic. At one natural logarithmic pixel of resolution one can nevertheless make the deletion uniform.

Put L=log X, δ=1/L, and put a square grid of mesh δ on the exponent plane, with both grid axes through the square-root seam point z₀=(1/2,1/2). Suppose an arbitrary set E_X can be covered by N_X pixels, and write A_X=N_X δ². Then
```
μ_X(E_X) ≪ δ + A_X^(1/5).
```
In each quadrant separately, with j switched coordinates (those above 1/2), the bound improves to δ + A_X^(1/(3+j)). Constants are absolute for the fixed marks (1,3). In particular one can discard a moving union of o(log² X) pixels. A moving rectifiable curve of length O(1), or its δ-neighborhood, costs O((log X)^(-1/5)); if the curve avoids the seam point by a fixed distance the stronger O(1/log X) holds. A finite number of components can be counted separately.

## Proof with a moving sieve level

Take max-norm distance ρ from z₀. For any cutoff r≥Cδ and pixel R outside ρ<r, work in its own quadrant. The same independent divisor switching used in the density theorem expresses the count by two marked divisors (original prime divisors on unswitched sides, complementary integer divisors on switched sides). The progression modulus is at most C' X^(1-r) and has an interval length comparable to X divided by the modulus, if the dyadic interval n∈[X/2,X−3] is used. The constants include the bounded factor from converting an original large divisor to its complementary factor. Use the two-, three-, or four-form upper sieve according to j, now with sifting level a small fixed power of the progression length. If C is sufficiently large, the logarithm of this length is at least a constant times rL uniformly, even as r tends to zero. All actual prime values being tested exceed the sifting level (they are the original twins or a switched divisor above sqrt X).

The resulting per-pixel bound is O(r^(−(2+j)) δ²). Indeed summing an unswitched residue prime with its log weight divided by that prime costs O(1) in a log interval of width O(1); for a switched divisor the complementary harmonic sum weighted by the bounded-on-average local sieve factor is likewise O(1), with the original prime log weight at most L+O(1) paid separately. The sqrt seam lines are grid boundaries; half-open ownership of those lines suffices.

The pixels meeting ρ<r lie within ρ<r+2δ. Their total mass is O(r+δ) by the one-coordinate sieve near sqrt X, uniformly for this moving cutoff because its progressions have length ≫sqrt X for small r (fixed larger r is trivial). Combine this with the pixel estimate to obtain
```
μ_X(E_X in quadrant j) ≪ r + δ + A_X r^(−(2+j)).
```
Choose r=max(Cδ,A_X^(1/(3+j))), with the trivial total mass bound covering large A_X. Any single rectifiable curve of length B is covered by O(1+B/δ) disks of radius 2δ by an arclength subdivision, hence that many pixels up to a constant, even if the curve varies with X. For a fixed positive separation from the seam the pixel bound directly gives O(Bδ+δ²).

This is a finite deletion theorem, not a positive main term. In particular sparse exceptional shapes can be removed without first extracting a limiting density, but the surviving power-sized pool still needs prime-weighted cancellation.
