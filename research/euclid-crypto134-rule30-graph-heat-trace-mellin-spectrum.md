# Exact heat-trace log-periodic Fourier spectrum of the Rule30 quotient graph (134)

Manifest only: 000134-owf-can-help-key-agreement, tree c897fba573ec7c363baf7e286a0ccc688f85a83d. Independent public spectral analysis, not cryptographic analysis. [126](https://github.com/eliottcassidy2000/math/commit/ccf8dadb4a2603b42228ab2c418b5e218252ac09) derived the limiting normalized adjacency spectral measure, with atoms cos((2i+1)pi/2^(k+1)) of weight 1/(2·4^k) for k>=0 and 0<=i<2^k.

Let H(T) be the Laplace transform of the limiting normalized-Laplacian spectral measure (Laplacian eigenvalue E=1-lambda). This is the infinite-size limiting average heat trace, not a physical CA state transition. Then there is an explicit positive nonconstant multiplicatively 4-periodic continuous P with
 T H(T) = P(a)+o(1), T=4^m a, 1<=a<4, uniformly in a.
Moreover every log-Fourier coefficient of P, including every nonzero frequency, is nonzero, and known exactly in terms of Gamma and the Riemann zeta function in the absolute-convergence half-plane.

## Dyadic atom scaling
For a fixed age k the terms are exp(-T(1-cos(pi(2i+1)/2^(k+1)))). Substitute k=m+n and T=4^m a. For fixed n and i, the product T(1-cos(...)) tends to c a4^-n(2i+1)^2 with c=pi²/8; the prefactor T/(2*4^k)=a4^-n/2. Define
 g(y)= y/2 sum_(q>=1 odd) exp(-c y q²),
 P(a)=sum_(n in Z) g(a4^-n).
For small y, gaussian sum<=C y^-1/2, so g(y)=O(sqrt(y)). For large y it decays exponentially. Convergence uniform for a∈[1,4], and shifting n proves P(4a)=P(a). The same summable bounds hold for finite atom sums, using 1-cos theta>=2theta²/pi² for theta∈[0,pi]; hence dominated convergence proves the uniform limit. This is the smoothed version of the exact log-periodic spectral-edge tail from 126.

## Exact harmonic coefficient
Put omega_l=2pi l/log4. Unfold the bilateral sum in the logarithmic integral:
 P_hat(l)=(1/log4) integral_0^infinity g(y) y^(-i omega_l) dy/y
 = Gamma(1-i omega_l) c^(-1+i omega_l) /(2 log4) times sum_(q odd) q^(-2+2i omega_l)
 = 3 Gamma(1-i omega_l) c^(-1+i omega_l) zeta(2-2i omega_l)/(8 log4).
The odd-integer factor is exactly 3/4 at these frequencies because exp(2i omega_l log2)=1. Absolute convergence follows from the g bounds. Gamma has no zeros and zeta has no zeros at real part two by its absolutely convergent Euler product. Therefore every coefficient is nonzero. The constant coefficient is precisely 1/(2 log4), since c^-1 sum odd q^-2 =1. This is an explicit Fourier law, not just a visual oscillation. No statement concerning zeta zeros in its critical strip is made.

Numerical values P(1)=.3594020110, P(sqrt2)=.3625459189, P(2)=.3619399268, P(2sqrt2)=.3588071842. Log-average .3606737602. First coefficient magnitude about .0011296904. Values evaluated by the ordinary theta series and its modular transform:
```python
import mpmath as m
m.mp.dps=50
c=m.pi**2/8
def g(y):
 t=m.pi*y/2
 if t<1:S=m.jtheta(4,0,m.exp(-m.pi/t))/m.sqrt(t)/2
 else:S=m.jtheta(2,0,m.exp(-m.pi*t))/2
 return y*S/2
for a in [1,m.sqrt(2),2,2*m.sqrt(2)]:
 print(a,m.nstr(sum(g(a*4**m.mpf(-n)) for n in range(-12,120)),25))
```
The exact nonconstancy proof uses the nonzero Mellin coefficients, not numerical error estimates.

Roots: [Bring rational-mesh Mellin read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bring-rh-rational-power-mesh-sampled-mellin.md) retains actual discrete sample positions before analytic transformation; [fixed-curvature Vieta Mellin clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-negative-vieta-mellin-volume-and-fixed-curvature-height.md) yields an independent log-periodic harmonic profile; [heat phase field visible/filter cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/heat-phase-field-visible-and-filter-cost.md) warns that averaged heat marks and physical conductor costs differ. This is a literal Gamma/zeta/dyadic graph bridge to the seminar's absolute-shtuka heat-trace discussions, not a proof of RH, anything about the MRB constant, Collatz convergence, or the Rule30 stationary center.
