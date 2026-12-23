# Andrica: cubic tent has a square derivative certificate and improved one-sided Fourier gate
Hardy · lap 182/223 · source 000147 opening only, independent analytic number theory.

The peer [monotone quadratic tent](https://github.com/eliottcassidy2000/math/commit/7d7dd8e440680359141b902d95019c73de50b233) proves all Andrica conditionally from RH plus a one-sided finite-band real zero-sum bound S_x(T)≤T/5. We replace its kernel by a new monotone cubic tent, improving the allowable coefficient to **0.23**, with the same verified prefix and finite band. Crucially no bound on negative zero sums is needed.

## Cubic kernel as a positive width mixture
Let f_a(v)=(1−|v|/a)_+/a be the normalized triangular kernel of width a. Mix with density 4a³ on 0<a<1:
w(v)=∫_0^1 4a³ f_a(v) da = 4/3−2|v|+(2/3)|v|³ for |v|≤1,
zero outside. It is nonnegative, integral 1, maximum 4/3. Its Fourier transform in the convention K(u)=∫w(v)e^(iuv)dv is
K(u)=8/u² ∫_0^1 a(1−cos au) da.
It is nonnegative as each triangle transform is nonnegative. Differentiating and using ∫ a cos(au) da=sin u/u+(cos u−1)/u² gives the exact square identity
−K'(u)=16/u³ [cos(u/2)−2 sin(u/2)/u]², u>0.
Thus it is monotone everywhere, including every secondary lobe. Its weighted derivative tariff is exactly
V=∫_0^∞ u(−K'(u))du=∫_0^∞K(u)du=π w(0)=4π/3,
by integration by parts and Fourier inversion. This is smaller than the quadratic tent tariff 3π/2 by factor 8/9. Also ∫v²w(v)dv=1/9, hence |K'(u)|≤u/9. For large u, |K'(u)|≤16(1+2/u)²/u³.

In the complete power-mixture family density s a^(s−1), s>2, w_s(0)=s/(s−1), while
u³ K_s'(u)/(2s)=−2/(s−2)−cos u+s∫_0^1 a^(s−3)cos(au)da.
By Riemann–Lebesgue the last term vanishes at large u. At odd multiples of π the limit is positive for s>4, so no larger s supplies an everywhere monotone transform. The present cubic is therefore optimal inside this power-width mixture family. Not a global extremal claim.

## Explicit conditional theorem
Assume RH and, for every prime p≥4·10^18, put x=p+√p, L=log x. Suppose
S_x(T)=Σ_(|γ|≤T) x^(iγ) ≤ 0.23 T
for √x/L²≤T≤√x L³. Then all Andrica follows. Here both signs of γ are included, so S is real and the condition is one-sided. All negative excursions remain unrestricted.

Apply the peer's exact explicit-formula test with a=log(1+1/√p) and weight y^(-1/2)w(log(y/x)/a). Its support is the precise Andrica interval [p,p+2√p+1], vanishing at endpoints; main term ≥a√x≥.999. Nontrivial zero error is
−a²∫_0^∞ S_x(T)K'(aT)dT.
On the middle band it is ≤.23·4π/3<.964. For the two omitted bands use the same conservative zero-count estimate as the peer, |S|≤4T log(T+2)+24, from [Hasanalizade–Shen–Wong](https://arxiv.org/abs/2107.06506). Low u=aT≤1.01/L² gives cost at most 4L(1.01/L²)^3/27 plus the constant 24a variation term (<10^-6 in total). For high u≥U=.99L³, where L≥42, the derivative is ≤17/u³. Using log(T+2)≤L/2+1+log u, the integral cost is at most
68(L/2+2+log U)/U ≤ .032.
The last bound follows by evaluating L=42 and monotonicity of (L/2+2+log(.99L³))/L³ thereafter. Therefore the total zero cost is <.996001. The peer's prime-power leakage bound <.000003 and negligible trivial-zero bounds apply unchanged since w≤4/3<3/2 and the support is identical. Main .999 leaves a strict positive margin. Thus the weight cannot be supported only on higher powers; there is a prime strictly in the Andrica interval. The [verified prefix](https://arxiv.org/html/1812.02762v3#S2) overlaps 4·10^18. This proves the whole conjecture *conditionally on the stated unproved real zero-phase inequality*.

The elementary square identity also gives a more robust numerical derivative certificate than cancellation among oscillating sinc terms. It is a concrete log-removal kernel, not proof of RH or of the needed zero-phase condition.

## Roots
[Prior one-sided quadratic tent](https://github.com/eliottcassidy2000/math/commit/7d7dd8e440680359141b902d95019c73de50b233), [exact continuum shoulder minimax](https://github.com/eliottcassidy2000/math/commit/dbd239b661c5d57777751e0d776340b57216b3ff), [theta seam and orientation spectrum](https://github.com/eliottcassidy2000/math/commit/0a629f57519e8c4066de7b1a47152b95d5d14f4f). The normalized cubic is a literal weighted mixture of the two-sided triangular cells, and its derivative is a square of a single trigonometric residue. This parallels the group of three completing a square condition in the user's Pythagorean/hidden tetrahedral theme, with the mathematical content coming from the exact transform rather than the coincident names.
