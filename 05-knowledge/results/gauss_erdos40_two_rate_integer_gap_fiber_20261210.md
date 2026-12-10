# Erdős #40: two Abel scales already force the integer-fiber obstruction

Let A have at most R ordered representations per sum. Write R_0=2 floor(R/2)≥2, L=R_0−1, c=liminf A(x)/sqrt(x), and δ=L−πc²/4. The [arithmetic gap-fiber proof](https://github.com/eliottcassidy2000/math/commit/748d33c613f9eaf2b3339063c448c35c536d5013) uses all positive integral Abel rates and a nonatomic limit. Two rates already suffice. This gives a quantitative L² stability estimate for the entire difference profile and an explicit, cap-dependent, arithmetic obstruction. Its numerical gap is weaker than [the cap-independent analytic one](https://github.com/eliottcassidy2000/math/commit/05eaf9d2db5fc952d02856a96b9b598ac389269c).

## A stability estimate that does not identify the limiting set

For X→∞, let d_X(k)=Σ_(a−b=k) exp(−(a+b)/X) for k≠0, and define G_X(t)=d_X(floor(Xt)) with the k=0 bin set to zero. For t≠0 define
```
D_L(t) = (L/π)e^(−|t|) I(|t|),
I(t) = ∫_0^∞ e^(−2u)/sqrt(u(u+t)) du .
```
Then
```
limsup_X ∫_R |G_X−D_L|² ≤ 2Lδ.
```

Take any sequence of scales and extract a subsequence with a weak local tangent μ of X^(-1/2)Σ δ_(a/X). The counting bound A(x)≪sqrt(Lx) gives tightness with exponential weights; the liminf lower envelope gives μ([0,t])≥c√t at continuity points. Put ν=e^(−u)μ, β=(∫e^(−2u)dμ)^2, and D=ν*ν̃. The weak L² convergence G_X⇀D and the norm bound limsup ||G_X||²≤Lβ follow by the off-diagonal Parseval estimate in the cited arithmetic proof: subtract the exact difference diagonal after applying r_off(n)²≤R_0 r_off(n), and the sum diagonal contributes o(1). In particular D is an L² function. Plancherel gives ||ν*ν||²=||D||². The pairing of ν*ν with e^(−t)1_(t≥0) is β. Thus
```
(L−δ)/2 ≤ β ≤ L/2 .
```
The left inequality is the cumulative lower envelope; the right is 2β²≤||D||²≤Lβ.

The orthogonal projection of ν*ν onto e^(−t)1_(t≥0) is exactly H=2β e^(−t)1_(t≥0). Put ν_0(dt)=sqrt(2β/π) e^(−t)t^(-1/2)1_(t>0)dt. Its sum convolution is H by the elementary beta integral, so its difference convolution is D_β=(2β/L)D_L. On the Fourier side both difference convolutions are the absolute values of the corresponding sum-convolution transforms. Because absolute value is 1-Lipschitz, we get
```
||D−D_β||² ≤ ||ν*ν−H||² = ||D||²−2β².
```
Combining this with the weak L² Pythagorean identity cancels the unknown tangent norm:
```
limsup ||G_X−D_β||² ≤ Lβ−2β² ≤ Lδ/2.
```
Finally ||D_L||²=L²/2 and ||D_β−D_L||≤δ/sqrt(2). As 0≤δ≤L, the triangle inequality gives the stated bound. Every sequence has such a further subsequence, giving the actual limsup, not just a selected tangent. If c=0 the same argument works with the zero projection allowed.

## The exact arithmetic comparison

On the same gap k, let x_b=e^(−(2b+k)/X) for pairs b,b+k∈A. Squaring the Abel weights gives
```
d_(X/2)(k) = Σ x_b² ≤ (Σ x_b)² = d_X(k)² .
```
In particular G_(X/2)(2t)≤G_X(t)^2 for t>0 once k=floor(Xt)≥1. This uses the actual shared list of pairs. Independent estimates for the two gap families do not give it.

For t≥1, integrate the upper bound using u+t≥t, and integrate a lower bound on u∈[0,1/2]. They give
```
I(t) ≤ sqrt(π/(2t)),      I(2t) ≥ e^(-1)sqrt(2)/sqrt(2t+1/2) > 1/(4sqrt(t)).
```
Hence on J=[T,T+1] with T=16L²,
```
D_L(2t)−D_L(t)^2
 ≥ e^(−2t)[L/(4πsqrt(t))−L²/(2πt)]
 ≥ e^(−2(T+1))/128 = m.
```
The last step uses sqrt(t)≥4L and sqrt(t)≤sqrt(17)L. Also D_L(t)≤1 there. At every t∈J at least one of |G_X(t)−D_L(t)| and |G_(X/2)(2t)−D_L(2t)| must be ≥m/8: otherwise the exact arithmetic inequality cannot bridge the template's gap m, since (D_L(t)+m/8)^2≤D_L(t)^2+3m/8. Integrate the sum of the squared errors over J. Its limsup is at most 2Lδ+Lδ=3Lδ, the second coefficient coming from the change of variable 2t. Therefore
```
δ ≥ exp(−4(16L²+1))/(3,145,728 L).
```
No normal family, log test, compactness of a space of integer point measures, or higher Abel rates are used. The useful output is the stability inequality and the same-gap two-rate compatibility test, rather than competition for the best numerical constant.

## Exact checks for the conservative constants

```python
from fractions import Fraction as F
# e<3 and pi<22/7; t≥1 makes 2t+1/2≤(5/2)t.
assert F(2,9)/F(5,2) > F(1,4)**2
assert F(17) < F(17,4)**2
assert 8*F(22,7)*F(17,4) < 128
assert 3*8**2*128**2 == 3_145_728
```
