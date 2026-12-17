# A residue-class split at the first shared-offset blank

Follow-up to the [shared-mode saturation and quota theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/82d135fb61fbe272d7353867eec3a377b4521154/research/artin-exact-saturation-with-common-mode-and-blank.md). This is the scalar two-site experiment f(x)=(x,x²), not a claim about an arithmetic Artin frequency grid or a shtuka. It applies [atlas A06/B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): retain the common nuisance direction and the *joint* allocation, rather than rounding three quotas independently.

## Result

With integer budget B and shared-offset variance λ=3/B+μ/B², fix μ in [4,8]. For all sufficiently large B in the indicated residue class and μ unequal to its threshold, the optimal design uses zero blanks below the threshold and one blank above it:

| B mod 3 | threshold in μ | k₁−2B/3 below | k₁−2B/3 above |
|---|---:|---:|---:|
| 0 | 7 | 0 | −1 |
| 1 | 5 | 1/3 | −2/3 |
| 2 | 6 | −1/3 | −1/3 |

Here k₁ counts reads at the smaller positive site. The exact first local crossing satisfies λ=3/B+μ_*/B²+O(B⁻³); no claim at equality μ=μ_* itself. Two or more blanks are strictly suboptimal throughout this window once B is large.

## Proof

Saturation reduces the design to positive sites x and 1 with quotas k₁,k₂ and z blanks. In the peer formula write the positive magnitudes A=1/[x(1−x)], C=1/(1−x), and the offset cancellation magnitude D=1/x. The loss is V=A²/k₁+C²/k₂+D²/(z+1/λ).

Set τ=Bλ, q=(k₁,k₂,z+1/λ)/B, W=Σq=1+1/τ, and L=A+C+D=2/[x(1−x)]. The exact square-gap identity is
```
BV = L²/W + Σ (vᵢ−Lqᵢ/W)²/qᵢ,  v=(A,C,D).
```
Taking z=0, x=1/2 and k₁ nearest to 2B/3 gives BV=64/W+O(B⁻²) uniformly in the stated μ interval. Therefore every optimum has x=1/2+O(B⁻¹) by the strict quadratic minimum of L², and q differs from (2/3,1/3,1/3) by O(B⁻¹) by the square-gap identity (qᵢ≤W). Hence the variables d=B(x−1/2), a=k₁−2B/3 and z are bounded uniformly. This justifies expanding before minimizing over integer quotas.

Expansion gives BV=48+4μ/B plus B⁻² times
```
480d² + (288z+144a−16μ)d
 + 54a² + 108(z+a)² + 108z² − 24μz
```
with uniform error O(B⁻³). The optimal d to this order is (16μ−288z−144a)/960. Eliminating it, the quadratic becomes (12/5) times
```
Q(a,z)=63a²+72za+72z²+μ(a−8z)
```
minus 2μ²/15 (independent of quotas). Completing the square gives Q≥(360z²−60μz)/7−μ²/252, which for z≥2 and μ∈[4,8] exceeds 68. The z=0 choices in the table have Q≤10. For z=0 or 1, the minimizing a is the nearest point of Z−2B/3 to −(72z+μ)/126; this gives the displayed allocations. The difference Q(z=1)−Q(z=0) is 63−9μ, 45−9μ or 48−8μ, respectively.

For the exact crossing near each threshold, the two remaining quota choices have unique optimizing x near 1/2, by the positive second derivative of the leading objective at (τ,x)=(3,1/2). The implicit function theorem gives their analytic minimized losses in (1/B,μ) near the limiting threshold. Divide their difference in BV by B⁻² and apply the same theorem again: the limiting slope is −(12/5)·9 or −(12/5)·8, nonzero. This proves the local crossing and the O(B⁻³) remainder in λ.

The continuous quota model activates a blank at τ=3. Indeed for fixed x, a nonzero blank quota is feasible at the proportional optimum precisely when τ>(1+x)/(1−x). For τ≥3 the unrestricted minimizer x=1/2 is feasible. For τ<3 the positive-blank branch, if present, is restricted to x<(τ−1)/(τ+1)<1/2 and its value is strictly decreasing there; it does not win in the interior. The integer residue-class split is therefore invisible to the continuous relaxation.