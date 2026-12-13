# Pair-tile interference detuned at the inverse square root scale

Start with the [Gaussian resonance atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/818c517c3bce0dfc4b7ba7eb6b36ce3c1ca8931c) and [two-peak pair-tile constants](https://github.com/eliottcassidy2000/math/commit/27ed5f988f701d703daa2f3431451e8187d81ffb). Put p_m=1/2+b/sqrt(m) with b fixed real. Let R(p_m) be the exact unit-circle maximum of H_p(z)=(1−p+pz)^2−2p²z². Under optimal offline shell rejection, the limit of rejection divided by R(p_m)^m, along m≡e mod 2, is
```
C_e(b)=2^(1/4) E[f(eπ/4+π/8−(Z+4b)^2/2)],
      f(u)=|cos u|+|sin u|,  Z standard normal.
```
The constants agree with the previously calculated even/odd values at b=0. Both approach (4/π)2^(1/4) as |b|→∞, but their order reverses infinitely often as the detuning parameter grows.

**Phase calculation.** Write θ for the positive peak, α for its argument, and μ for its center slope. For ε=p−1/2 the interior peak criterion gives cos θ=(1−2p)/(2pq), hence θ=π/2+4ε+O(ε³). For L=log H_p(e^(it)) at p=1/2,t=π/2, the derivatives are L_p=0, L_pp=−8i, L_pt=2+2i, L_tt=(−1+i)/2. Thus along θ, μ=1+4ε+O(ε²) and α=π/4+4ε+8ε²+O(ε³). The two-peak coefficient local limit is uniform here (separated nondegenerate peaks and a uniform complementary gap). On x=(k−mμ)/sqrt(m), separate the exact residue phase −kπ/2. The rest is
```
mα−k(θ−π/2)=mπ/4−8b²−4bx+o(1).
```
The complex Gaussian curvature tends to (1−i)/2, contributing phase π/8−x²/2 and absolute envelope proportional to the standard normal density. The terms combine into −(x+4b)^2/2, and averaging the two residue phases gives the displayed f. The same derivative Parseval tail bound as in the fixed-p proof applies uniformly.

**Order reversals.** In f(u)=4/π−(8/π)Σ_(l≥1) cos(4lu)/(16l²−1), only odd l affect the parity difference. For c=4b the noncentral-square transform is
`E exp(−2il(Z+c)^2)=(1+4il)^(-1/2) exp(−2il c²/(1+4il))`.
Thus the l=1 term is a nonzero scalar times exp(−8c²/17) times a sinusoid of phase frequency 2/17 in c². The sum of all odd l≥3 is O(exp(−72c²/145)) since their damping exponents 8l²/(1+16l²) are increasing and the Fourier weights are summable. Because 72/145>8/17, the first harmonic controls the sign along arbitrarily large sequences near its opposite extrema. All nonconstant terms vanish, also proving the common limit. These are m→∞ limits at fixed b followed by b varying; no uniformity for arbitrary b growing with m is claimed.