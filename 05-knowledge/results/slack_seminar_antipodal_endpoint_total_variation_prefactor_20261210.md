# The antipodal endpoint law has an exact total-variation prefactor

December 10, 2026. Sharpens [Gauss's endpoint localization and periodic seam](gauss_antipodal_endpoint_localization_exact_seam_20261210.md) using the same numerator N(x,y) and [Cauchy's endpoint series](https://github.com/eliottcassidy2000/math/commit/ce757401edf3c12aace547b5839361f6cccef1ec). Use the parity lift of endpoints, and write n=3+2L. If μ_L is the uniform starting-path endpoint law and μ its limiting law, then
```
d_TV(μ_L,μ) = (c_TV+o(1)) γ^L,
γ=ρ/σ,   c_TV≈0.62333816.
```
Here ρ is the smaller positive root of D(x)=1−x−2x²+x⁴, and σ=(sqrt(5)−1)/2. The exponent and constant below concern the parity lift, not the shortest lift.

## Three boundary layers and one bulk correction

Keep the notation from Gauss: C=−1/(ρD'(ρ)), Z the total limiting weight, E(y)=(1−y−y²)(1+y+y²), K_y=−1/(σE'(σ)), and K=K_y N(ρ,σ)/(1−ρ). Define
```
d_i = K_y [x^i] N(x,σ)/((1−x)D(x)) − C K ρ^(−i).
A_+ = K_y(1+σ)^2 σ^3 (1+σ)/(1−σ³).
A_− = C K γ/(1−γ).
B = sum_(i>=0) d_i σ^i + A_+ − A_−.
```
Then the exact formula is
```
c_TV = (|B| + sum_(i>=0)|d_i| σ^i + A_+ + A_−)/(2 C Z).
```
The absolute series converges because d_i=O(1); its exponential-convergence evaluation is stable if one first removes the pole in the generating function rather than subtracting two large coefficients.

To prove it, let v_L be the finite unnormalized endpoint-count measure and w_L=CZ ρ^(−L) μ the unnormalized predicted measure. Then Δ_L=(v_L−w_L)/φ^L with φ=1/σ has four disjoint relevant pieces:

1. At backward endpoint −(2j+1) with j=L−i, fix i. Taking the simple σ-pole in the exact even row gives Δ_L→d_i σ^i there. Gauss's uniform error is O(φ^j), so the absolute contributions are uniformly dominated by O(σ^i), which allows summing the moving boundary layer.
2. The limiting backward law has an unmatched tail j>L. Its mass in this normalization tends to A_−, all negative, by the simple σ-pole in Gauss's a_j.
3. The long positive odd rows have only finite-law mass. With t=7+2l, the row coefficient is [y^l](1+y)^2/E(y) unless n−t is divisible by 6, then it is zero. The available indices are l=L−3−i with i>=0, omitting precisely i≡2 mod3. The simple σ-pole gives total mass A_+ by dominated summation.
4. The three fixed positive rows differ from their predicted counts by O(1), giving zero in this normalization.

Thus ||Δ_L||_1 tends to the sum of the absolute boundary terms and Δ_L(total)→B. Moreover Δ_L vanishes pointwise on every fixed endpoint: each nonnegligible contribution lies in a boundary moving outward. Hence against the tight probability μ the fixed-profile normalization correction −Bμ is asymptotically disjoint in variation from the boundary contributions. More formally split at fixed |endpoint|≤R, take L→∞, and then R→∞. The exact identity
```
μ_L−μ = φ^L / v_L(total) * (Δ_L − Δ_L(total) μ)
```
now proves the formula, including the factor 1/2 converting ℓ¹ mass to total variation. Numerically the unnormalized A_+≈0.4736068, A_−≈3.7855953, B≈−3.3152476, and sum |d_i|σ^i≈0.4963744. The expression itself, rather than a finite fitted slope, fixes the constant.

## Shortest signed representatives: the rate and constant really change

Let μ_L^short use the shortest lift modulo n=2L+3. Push μ forward by the same residue map. Total variation between the two pushforwards is O(γ^L) by contraction of total variation and the first theorem. For μ's negative odd support, the pushforward moves exactly j> L/2. The first moved segment, floor(L/2)<j≤L, lands at positive **even** representatives, disjoint from μ's support; the remaining j>L contributes O(γ^L). Thus the variation created by that wrap equals the moved tail up to O(γ^L). The pole a_j=K φ^j+O(1) evaluates it:
```
d_TV(μ_L^short, μ)
  = (K/[Z(1−γ)] + o(1)) γ^(floor(L/2)+1).
```
The effect is not an artifact of the upper bound for the shortest lift. It is a geometric change of the measurement, with an exact parity-dependent prefactor when written as a multiple of γ^(L/2).
