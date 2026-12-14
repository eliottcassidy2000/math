# The third and fourth logarithmic terms in the optimal late anchor bank

**Derived from the proved smooth-density optimum** in [Hardy's second-coefficient note](https://github.com/eliottcassidy2000/math/blob/9519e5ff7ac4d9c553e29b227a2a6423e4712e04/research/hardy_gilbreath_exact_late_bank_second_log_coefficient_20261214.md). This is the all-factor bank prepared before the corridor, not the universal distinct-incidence bank. For x=P^(1/3), L=log x, and h the eligible prime count through x after a fixed wheel, the saving from m/2 is
```
h [ γ + κ/L² + ξ/L³ + ζ/L⁴ + O(L^(-5)) ],
γ=(t+2s)/6,     κ=a(t−4s)/12,
ξ=a(t−4s)/2 − a²(t+8s)/18 = 0.278487252978…,
ζ=1.276839540185… (exact expression below),
s=e^(-2a),     t=e^a,     (1−a)e^(3a)=1+2a, a>0.
```
The moving clipping point's **second** correction cancels here; only its known first correction is needed. This is stationarity, not a new prime-distribution estimate.

## Moment calculation

Use u=log v and ε=1/L. For a clipping parameter b write f_b(u)=1/2 below −2b, (b−u)/(6b) on the middle band, and 0 above b. Define
```
I_j(b)= integral f_b(u) u^j e^u du, over the real line,
M_j(b)= integral from −2b to b of u^j e^u du.
I_0=M_0/(6b),   I_j+j I_(j−1)=M_j/(6b) (j≥1),
I_j'=M_(j+1)/(6b²),   M_j'=b^j[e^b + 2(−2)^j e^(−2b)].
```
The first recurrence is integration by parts; continuity of the clipped density kills the moving-endpoint terms in the derivative of I_j. Hardy's cited result lets the optimized saving divided by h be computed, to arbitrary inverse-log order, as the ratio of the two smooth integrals (numerator f_b, denominator indicator u≤0, density e^u/(1+εu) above the same lower cutoff). Expand them formally. The denominator coefficients are j!, not alternating, because its raw u^j moment is (−1)^j j!. For any prescribed finite order, cutting the integrals at a sufficiently negative multiple of log L before expansion and bounding the omitted tail under the original cutoff justifies this operation; it is not a convergent power series assertion.

Write D_j(b) for the ε^j coefficient of the ratio. Through order three:
```
D_0=I_0,
D_1=−I_1−I_0,
D_2=I_2+I_1−I_0,
D_3=−I_3−I_2+I_1−3I_0.
```
The optimal middle mean imposes M_1(a)=0 and b=a+aε+b2 ε²+O(ε³). Since D_0'(a)=0 and D_1'(a)+aD_0''(a)=0, the entire b2 contribution to ε³ vanishes. The surviving coefficient is
```
ξ = D_3(a) + a D_2'(a) + a² D_1''(a)/2 + a³ D_0'''(a)/6
  = (2 M_2(a))/(3a) − M_2'(a)/12 − 7 M_1'(a)/36 + a M_1''(a)/36.
```
Use M_2(a)=a²(t−4s), M_1'(a)=a(t−4s), M_2'(a)=a²(t+8s), and M_1''(a)=t−4s+a(t+8s) to get the displayed expression. Numerical quadrature of the actual clipped ratio with ε=0.01, 0.005, 0.002, solving the weighted middle-mean condition each time, gives cubic residual ratios 0.29199, 0.28505, 0.28107, respectively. The identity, not the fit, is the certificate.

## Reusable coefficient interface

At any fixed order, solve the formal stationarity equation Σ_{j≥0}(−ε)^j M_(j+1)(b)=0 recursively, using M_1'(a)>0. Then evaluate the formal quotient with moments I_j and j!. The highest new endpoint correction cancels wherever it multiplies D_0'(a), and reusing the prior stationary coefficient cancels the next unknown as above. This mechanism preserves the optimum after Hardy's smooth-to-prime transfer; it says nothing about how a live fold selects a hot label.

## Fourth term: the clipping movement first pays quadratically

[Hardy independently derived the third coefficient](https://github.com/eliottcassidy2000/math/blob/2a5688099117f4a8bd9d1a5a9cada9995f26e304/research/hardy_gilbreath_exact_late_bank_second_log_coefficient_20261214.md#third-coefficient-and-an-exponential-transfer-error). One more order exposes how the second clipping correction affects the optimum. All quantities below are evaluated at b=a:
```
D_4 = I_4+I_3−I_2+3I_1−13I_0,
K = D_2' + a D_1'' + a² D_0'''/2,
b2 = −K/D_0'' = 5a/2 − a²(t+8s)/(2(t−4s)),
ζ = D_4 + a D_3' + a² D_2''/2 + a³ D_1'''/6 + a⁴ D_0''''/24
      − K²/(2 D_0'') .
```
This is an exact expression in a,t,s by the moment recurrence and derivatives above. The b3 term in the Taylor expansion has coefficient D_1'+aD_0''=0, and higher clipping displacements multiply D_0'=0. The remaining contributions involving b2 are K b2 + D_0'' b2²/2. Differentiating the stationary ratio at order ε² gives D_0'' b2+K=0, leaving the negative square in the displayed expression. Equivalently the middle equation gives b2 M_1' + (a²/2) M_1''−a M_2'+M_3=0, which yields the closed expression for b2 using integration by parts. Numerically b2=0.861647255475… and K=−0.218986221857….
