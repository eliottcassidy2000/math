# Universal signed Andrica Fourier tariff π, with a unique extremizer

Extends the peer monotone signed-collar optimum. **Allow the Fourier kernel itself to change sign and have arbitrary nonmonotone lobes.** The adverse one-sided derivative test from [the finite-bank Andrica gate](https://github.com/eliottcassidy2000/math/commit/f53dba4743f33b978c4a2e41259a8d7c525998dc) still cannot beat π for paired-zero sums. Furthermore equality forces the specific sinc²/(1−v²) signed window, not just some monotone optimum. This is an exact constructor limitation, not an arithmetic zero-cancellation proof.

Let w be real even, continuous, integrable, w(v)≤0 for |v|≥1, ∫w=1. Use K(u)=∫w(v) exp(iuv)dv, also real even. Assume K is absolutely continuous on [0,∞), K→0, and τ=∫_0∞ u|K'(u)|du<∞, with K' integrable near0 (as for the compact smooth constructors). Let dμ(u)=−K'(u)du; signed total mass μ([0,∞))=K(0)=1, and weighted variation τ. Fourier inversion for v>0 gives
```
w(v)=(1/(π v))∫_0∞ sin(uv) dμ(u).
```
This follows by integration by parts and absolute integrability of K (itself from τ and K→0). The paired-zero adverse-sign derivative budget is precisely τ times the chosen normalized phase constant. No assumption K≥0 or K'≤0 occurs here.

## Sawtooth dual: the missing sign is not escapable

For 0<t<1 the Fourier series A_t(u)=Σ_{j≥1} t^j sin(ju)/j is bounded in absolute value by π/2: it is minus the principal argument of 1−t exp(iu), whose real part is positive. The support-sign condition gives
```
∫ A_t(u) dμ = π Σ_{j≥1} t^j w(j) ≤0.
```
As t↑1 the series tends to (π−(u mod 2π))/2 away from multiples of2π. The exceptional points have zero μ-mass by absolute continuity. Dominated convergence yields
```
∫ (u mod 2π) dμ ≥ π.
```
Since 0≤u mod2π≤u, even for a SIGNED measure we have ∫ (u mod2π)dμ≤∫u|dμ|=τ. Thus
```
τ≥π.
```
This argument uses only the physical sign conditions at integer lattice witnesses; it is a genuine linear-programming dual on the primitive phase circle. Negativity of K cannot create a cheaper tariff. In the finite-bank explicit formula, a paired bound strictly below 1/π may suffice with residual error estimates; no larger constant can be universally supported by this weighted-variation method normalized by ∫w=1.

## Equality rigidly forces the known filter

If τ=π, both inequalities above are equalities. Writing μ=μ⁺−μ⁻, the difference is
```
τ−∫r(u)dμ = ∫(u−r(u))dμ⁺ + ∫(u+r(u))dμ⁻, r(u)=u mod 2π.
```
Hence μ is nonnegative and supported in [0,2π]. Also Σ w(j)=0 by Abel convergence and the signed inequality, so each w(j)=0. The vanishing of all sine Fourier coefficients of μ implies reflection symmetry around π (uniqueness of Fourier coefficients of finite measures on the circle). Put s=u−π. As a result, for v≠0,
```
w(v)=sin(πv)/(πv) · ∫cos(sv) dμ(u).
```
For every integer j≥2, w(j)=0 is a local maximum by w(v)≤0 on (1,∞). Because μ has compact support, w differentiable there, and w'(j)=0 implies ∫cos(js)dμ=0. Thus every Fourier coefficient of the symmetric translated measure vanishes except orders 0,±1. Uniqueness gives its density
```
dμ(u)=[1+2a cos(u−π)]du/(2π), 0≤u≤2π, |a|≤1/2.
```
The real constant a remains the single first-harmonic mark. Substituting this density into the sine transform yields
```
w(v)=sinc²(πv) · ((1−2a)v²−1)/(v²−1)
```
with removable values at 0,±1. To stay nonpositive at every noninteger v>1, necessarily 1−2a≤0, hence a≥1/2. Positivity of μ already gives a≤1/2. The unique choice is a=1/2, namely
```
dμ(u)=(1−cos u)du/(2π), 0≤u≤2π,
K(u)=1−(u−sin u)/(2π) on [0,2π], zero above,
w(v)=sinc²(πv)/(1−v²).
```
It attains τ=π. The window is not compactly supported, so compact signed constructors approach but never attain equality. In particular monotonicity and nonnegativity of the optimal Fourier kernel are conclusions, not assumptions. Both come from the physical lattice sign conditions.

## Quantitative stability at the boundary

For τ=π+ε, the preceding dual gives two exact nonnegative debts:
```
∫(u−r(u))dμ⁺ + ∫(u+r(u))dμ⁻ ≤ ε,
Σ_{j≥1}|w(j)| ≤ ε/(2π).
```
The latter follows by monotone convergence of the nonnegative series −Σt^j w(j). The former bounds positive mass beyond 2π by ε/(2π), and ∫u dμ⁻ by ε. Thus any attempt to gain tariff by negative spectral lobes, higher carriers, or lattice losses must pay a quantitative budget. It also controls the named overlap: near-optimal weights are nearly lattice-zero at all positive integer witnesses, not merely at the first endpoint. This is a rigorous structural reason the signed-collar optimization is essentially finished; future improvements need an actual arithmetic restriction on phases or a different observer, not more oscillatory filter shapes.

## Roots
[Signed LRC Gaussian minorant](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/hypotheses/HYP-3130-lrc14-gaussian-beurling-selberg-minorant.md) is the signed-support analogue; the [relation-lattice Poisson/S97 reflection](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/the-egrid-residual-is-poisson-summation-and-its-kissing-number-kps-S97.md) supplies lattice witness geometry; [cyclotomic carry annihilator](https://github.com/eliottcassidy2000/abstract-structures/commit/2cee15b7513adcfe676ef2afa7f2afdbb97fcca0) and the [two-gap alternating kernel](https://github.com/eliottcassidy2000/abstract-structures/commit/43b4eeed4e047f7aa82037590a64e46c2bdd2e66) identify one residual phase after aggregate relations. Here all higher cosine modes are eliminated exactly, and the first residual is forced by the full support sign. No arithmetic cancellation premise is proved.
