# Three zero-resolvent traces recover the deadline string

Consider the [deadline string](https://github.com/eliottcassidy2000/math/blob/c5e639af32770880489c2a6ade8961ae117432d5/research/gilbreath-capacity-optimal-deadline-spectrum-endpoint-masses.md) with mass dx+aδ_0+bδ_L, unknown L>0 and endpoint masses a,b≥0, and energy ∫|f'|². Let λ_j=(1+ω_j²)^−1 be its nonconstant squared correlations. Three spectral sums
```
T_k = Σ_j [λ_j/(1−λ_j)]^k, k=1,2,3
```
determine L and the unordered pair {a,b}. In general the first two sums do not suffice. No high-frequency asymptotic or frequency root-finding is needed. One signed endpoint read, specified below, recovers the orientation.

## Extract the three coefficients

Write S=a+b, P=ab, and form the elementary symmetric sums of the inverse eigenvalues:
```
A=T_1,  B=(T_1²−T_2)/2,  C=(T_1³−3T_1 T_2+2T_3)/6.
```
The positive eigenfrequencies are the nonconstant roots of
```
(1−Pω²) sin(Lω) + Sω cos(Lω) = 0.
```
This comes from f'(0)=−aω² f(0), f'(L)=bω² f(L). The expression divided by (L+S)ω is entire in z=ω² of order 1/2, with value 1 at zero. The energy identity shows that its zeros in z are positive, and the separated boundary conditions make the zeros simple: the initial value determines the solution, and differentiating the boundary mismatch in z at a root gives its nonzero mass norm (including the boundary masses). The genus-zero product is therefore ∏_j(1−z/ω_j²). Its first three alternating coefficients are
```
A = [L³/6+SL²/2+PL]/(L+S),
B = [L⁵/120+SL⁴/24+PL³/6]/(L+S),
C = [L⁷/5040+SL⁶/720+PL⁵/120]/(L+S).
```
The first is exactly the [resistance trace](https://github.com/eliottcassidy2000/math/blob/4e9bd06edc02aacced86f6b3de83be43c88d2c05/research/gilbreath-deadline-string-zero-resolvent-trace.md).

## Resolve the cubic without a branch ambiguity

Set x=L², r=L/(L+S), q=P/[L(L+S)]. The three coefficients in normalized form are
```
A/x   = 1/2 − r/3  + q,
B/x²  = 1/24− r/30 + q/6,
C/x³  = 1/720−r/840+ q/120.
```
Eliminate r and q:
```
F(x) = x³/5040 − A x²/280 + Bx/14 = C,
r = 15/8 − (15/2)A/x + 45B/x²,
q = 1/8 − (3/2)A/x + 15B/x².
```
Every admissible x has 0<x≤6A because r≤1 and q≥0. Also F'(x)=x²q/210 when q is filled in by this formula; at an admissible root F'(x)≥0. On (0,6A) the derivative F' is strictly decreasing, since F''(x)=(x−6A)/840. Hence the portion of (0,6A] on which F'≥0 is an interval of strict increase, possibly ending at a horizontal tangent. There is at most one physical root. Then S=L(1−r)/r and P=x q/r and the two masses are the roots of u²−Su+P. This also provides an admissibility test: require 0<r≤1, q≥0, S²≥4P and check the coefficients.

Two traces leave a genuine interval of possibilities at every point with distinct positive endpoint masses. For example, (L,a,b)=(1,1,2) gives A=11/12 and B=7/60. Vary x near 1 while fixing these two coefficients and compute r,q by the last two formulas. Positivity and positive discriminant persist by continuity, giving strings of distinct lengths with the same T_1,T_2. Where both masses are positive the inverse equation has strictly positive derivative; near a zero endpoint the derivative test alone cannot guarantee Lipschitz recovery of the length.

## One oriented read after the three unordered ones

Let K(u,v)=Σ_j φ_j(u)φ_j(v)/ω_j² with mass-orthonormal eigenfunctions φ_j. It is the reproducing kernel for mean-zero evaluation in the energy norm. From the [resistance identity](https://github.com/eliottcassidy2000/math/blob/4e9bd06edc02aacced86f6b3de83be43c88d2c05/research/gilbreath-deadline-string-zero-resolvent-trace.md), K(u,u)+K(v,v)−2K(u,v)=|u−v|. Integrating in v against the mass measure leaves no mixed term, since each eigenfunction has mass mean zero. Subtracting the two endpoints thus gives the signed read
```
K(0,0)−K(L,L) = (b−a)L/(L+S).
```
The interior contribution cancels, and the read is positive exactly when the right endpoint is heavier. Unoriented spectral data cannot resolve reflection, even if the entire spectrum is given.

The structure is related to the [three-root chart](https://github.com/eliottcassidy2000/absolute-shtuka/blob/58c48878386f7e1f115006d7e0269331dc120b2c/sources/littlewood-project03-binary-three-root-all-precision-and-noise.md): the symmetric readings have an exact reconstruction count within their model, but a separately marked measurement is needed for ordered information. This proves an inverse theorem for the synthetic string, not an identification of a law of consecutive-prime gaps.
