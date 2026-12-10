# One scaling profile across the cosine-gate gap-opening threshold

Let F(z)=cos(tz)+A cos(sz), with fixed 0<s<t and irrational s/t. Denote by L_A(y) the limiting number, per unit real length, of zeros with |Im z|>y, counted in both half-planes. At y=0 take the limit from above, excluding real zeros. Use the [exact winding law for the height distribution](https://github.com/eliottcassidy2000/math/commit/cde01a621839659643be57c2a331058a1beb55f2). The previously separate real leakage, cubic threshold, and lower square-root edge all arise from a single uniform profile.

Put D=t²−s² and scale
`A=(t/s)(1+λ ε²),   y=ε x,`
with x≥0 and λ both in arbitrary fixed compact sets. As ε decreases to zero,
`(t−s)/π − L_A(εx) = ε³ Φ_λ(x) + O(ε⁴)`
uniformly in those sets, where
`Φ_λ(x) = (2stD/π²) sqrt[(x²/3−2λ/D)_+] · (4x²/9−2λ/(3D)).`
Here w_+=max(w,0). The error improves to O(ε⁵) on compact subsets off the turning curve x²/3=2λ/D. In the region strictly below a positive gap the deficit is identically zero for all sufficiently small ε.

### Derivation

In the winding formula write a=A cosh(sy)/cosh(ty), b=A sinh(sy)/sinh(ty), and use the limiting value for b at y=0. Near this threshold the upper endpoint stays away from zero, so the only clipping comes from b≥1. The complement angles α=π/2−φ and β=π/2−ψ then obey
`sin²α = (1−b²)_+/(a²−b²),   β=arcsin(a sinα),`
with both zero if b≥1. The deficit from (t−s)/π equals 2(tα−sβ)/π².

Taylor expansion gives a=(t/s)[1+(λ−Dx²/2)ε²]+O(ε⁴) and b=1+(λ−Dx²/6)ε²+O(ε⁴). Since a²−b²=D/s²+O(ε²) is uniformly positive, setting w=x²/3−2λ/D gives α=εs sqrt(w_+)+O(ε²). The error improves to O(ε³) away from w=0 by smoothness of the square root there. Finally
`β=aα+(a³−a)α³/6+O(α⁵),`
so
`tα−sβ=t(Dx²/2−λ)ε²α−[tD/(6s²)]α³+O(ε⁵).`
Substitution gives Φ once w>0 and gives zero to leading order when w≤0. The cancellation of the linear-in-height terms is why the scale is ε³ rather than ε.

### Three consequences

- **Subcritical:** as η=As/t−1 rises to zero from below, the lost nonreal density at y=0 is asymptotic to [4st√2/(3π²√D)]·|η|^(3/2). The same amount is gained by the atom of real zeros since the total density is t/π.
- **Critical:** Φ₀(x)=8stD x³/(9√3π²), recovering the cubic onset at y=0.
- **Supercritical:** the scaled gap edge is x₀=√(6λ/D) for λ>0; within this profile the rise at x₀ is proportional to √(x−x₀). In unscaled coordinates the gap edge is y_-=√(6η/D)(1+O(η)). The coefficient of √δ in the physical edge law is asymptotic, for η↓0, to (4st/π²)·√(2/3)·(6/D)^(1/4)·η^(5/4). For this last claim one can expand directly at the exact edge: the slope of y²/3−2η/D is asymptotic to 2y_-/3, and the bracket in the profile is asymptotic to 2η/D, as also follows by expanding the exact edge coefficient.

This is a distributional crossover for the cosine filter only, not a prime-side inequality.
