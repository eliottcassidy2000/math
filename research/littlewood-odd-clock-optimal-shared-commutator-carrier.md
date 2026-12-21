# Optimal shared-bit auxiliary group before the odd-clock winding

Allow one central involution z to record **any nonempty shift-invariant set of long distances** on the 2ℓ named heights, where ℓ=2k+1≥3, with all distances ≤k commuting. The exact minimum auxiliary translation order over these choices is
```
  2^(ℓ+2).
```
One set attaining it uses **all** the distances k+1,…,ℓ. This optimizes the shared-bit auxiliary group, not the order of a full marked finite local model. It extends [Gauss's one-distance law](https://github.com/eliottcassidy2000/math/blob/340f34130c4278b83d663b8a43b792ec057033cb/research/gauss-odd-clock-single-distance-shared-commutator-exact-price.md) and [Shannon's antipodal carrier](https://github.com/eliottcassidy2000/math/blob/a927539af0b1c51d2831045498a04c02dfa1adba/research/shannon-odd-clock-first-winding-forces-full-commutation.md).

## Rank lower bound

Let f be the first row of the binary circulant commutator matrix, regarded as a periodic sequence with period 2ℓ. It has a run of ℓ=2k+1 zeros, centered at distance zero. Its row rank r is the dimension of the cyclic span of f; since the shift is invertible, its restriction to this cyclic span has a monic minimal polynomial of degree r with nonzero constant. Evaluating that relation at each position gives an invertible recurrence of order r for f. A nonzero such sequence cannot have r consecutive zeros, so r≥ℓ+1. Products of height names in distinct binary commutator cosets cannot coincide modulo the center (commute their difference with a suitable marked generator), so any group has at least 2^r central cosets and at least two central elements.

For the contiguous long support, the circulant polynomial is X^(k+1)(1+X+⋯+X^(ℓ−1)). Its gcd with X^(2ℓ)−1 over F₂ is exactly the length-ℓ sum of degree ℓ−1. Thus the rank is ℓ+1. A rank calculation alone is not sufficient for attainment: quotienting the radical must preserve the rotating names and cannot accidentally kill z.

## Lift the rotating radical without losing z

Start with the class-two group on the height names g_i, i mod 2ℓ, all involutions, and central z of order two, with commutators given by this long-support matrix. The bilinear binary carry construction realizes an initial group of order 2^(2ℓ+1). The cyclic shift permutes the presentations, so has order dividing 2ℓ.

For 0≤i<ℓ put c_i=g_i g_(i+ℓ). The antipodal marks do not commute, so c_i²=z. The two corresponding rows of the long-support matrix are complementary; hence a c_i commutes with each height name up to exactly z, and the c_i commute with one another. Consequently c_i c_j^(-1) is central of order dividing two. The shift sends c_i to c_(i+1) until the last one, when it sends c_(ℓ−1) to c_0^(-1). Simply identifying all c_i would therefore kill z.

Instead put u_i=c_i^((-1)^i). Since ℓ is odd, the shift sends u_i to u_(i+1)^(-1) **also at the seam**. Kill the central elements u_i u_0^(-1) for 1≤i<ℓ. Their binary vectors are independent (opposite pair i plus opposite pair 0), and span the radical, whose dimension is ℓ−1 by the rank calculation. Since they are commuting involutions independent modulo z, their subgroup does not contain z. The shift preserves it, because it sends a difference to the inverse of another difference. The quotient therefore has order 2^((2ℓ+1)−(ℓ−1))=2^(ℓ+2), unchanged named commutators, and the marked rotation.

The carrier realizes genuine pre-winding noncommutation when taken alongside a faithful-enough genuine finite quotient, using the [four-crossing depth argument](https://github.com/eliottcassidy2000/math/blob/0f402f52d3bb82a4a77ede96b8b3662404cb8a21/research/euler-odd-clock-sharp-commutation-threshold-finite-witnesses.md) on each long pair. At ℓ=3 the optimal auxiliary order is 32, tying the single-leg optimum; at ℓ=9 the mixed support gives **2¹¹** rather than the single-leg **2¹³**. The alternating inverse is the mark that makes this Ferrers-style radical quotient compatible with the full cycle.
