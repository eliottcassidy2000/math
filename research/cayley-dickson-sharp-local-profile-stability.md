# A sharp square-root error bound for the Gamma optimal profile

Fix 1≤n<3/2, s=3−2n∈(0,1], and a degree bound m≥1. Write L=L_n, f=L(1), V=||L|| at degree m, and let U_m be the normalized [beta-binomial factor](https://github.com/eliottcassidy2000/math/blob/9dc7f9c0ee0139e9dcc151180266aaefd546f6ca/research/cayley-dickson-signed-moment-budget-jacobi-radau.md). For every real even trig polynomial Q of degree ≤m with |Q|≤1, put Δ=V+L(Q). Then for each fixed R>0,
```
sup_{|u|≤R}|Q(u/m) − (2|U_m(u/m)|²−1)| ≤ C_(n,R) sqrt(Δ/m^s).
```
Using the limiting beta characteristic function instead of U_m adds O_R(1/m) (with the equal endpoint pair at n=1). The exponent 1/2 cannot be increased, even for Q that is built from a positive symmetric factor. The same bound with −Q treats the other extremum.

## Weighted reproduction

Factor (1+Q)/2=|A|² with A supported on frequencies 0,...,m, and set B=A−A(0)U_m. Write dW=sin(|θ|/2)^(−1−s)dθ/(2π). The constant potential of U_m cancels its cross term with B and gives
```
Δ/2 = (E−f)(1−|A(0)|²) + ∫ |B|² dW,    E=(V+f)/2.
```
Indeed d_k=∫(1−cos kθ)dW; the kernel energy of any zero-sum vector B is minus its weighted Fourier L² norm. The total energy of A is |A(0)|² E minus this norm. Substituting in L(Q) proves the identity. In particular E−f>0 and E−f is comparable to m^s with constants depending on n, by the exact Gamma formula.

Use the elementary Fourier plateau K_m=2F_(2m)−F_m, where F_j(θ)=sin²(jθ/2)/(j sin²(θ/2)). Its Fourier coefficients are one on |k|≤m, so convolution reproduces B. Also |K_m(v)|≤C m/(1+m|v|_circle)². With v=u/m−θ and |u|≤R, the circle triangle inequality gives |θ|_circle≤|v|_circle+R/m. Consequently
```
∫ |K_m(u/m−θ)|² sin(|θ|/2)^(1+s) dθ/(2π)
 ≤ C_R m^(−s) ∫_0^∞ (1+x)^(1+s)/(1+x)^4 dx ≤ C_R' m^(−s).
```
Cauchy–Schwarz now gives |B(u/m)|≤C_R sqrt(Δ/m^s). Since |A|≤1 and |A(0) U_m|≤1, the difference of squared moduli is at most 2|B|. The residual prefactor deficit 1−|A(0)|² is at most C_n Δ/m^s. This proves the result (for Δ/m^s≥1 use the trivial bound two). The limit profile estimate follows by conditioning the beta-binomial on its beta parameter: (1−X+Xe^(iu/m))^m = exp(iuX)+O_R(m⁻¹) uniformly for X∈[0,1].

## A matching perturbation

Let M_m be the characteristic polynomial of the probability on the nearest grid points to m/2: one point for even m and an equal pair for odd m. Take A_η=(1−η)U_m+η M_m for 0<η<1/2 and Q_η=2|A_η|²−1. This is admissible and has A_η(0)=1. Its deficit is exactly 2η²∫|M_m−U_m|²dW, at most C_n η²m^s by the bound |M_m−U_m|≤min(2,2m|θ|). On a fixed small positive u, the centered rescaled factors are real. The midpoint factor tends to one, but the beta factor has strictly positive variance (also at n=1), so its centered characteristic function is strictly between zero and one there. Their difference is bounded below, and the squared-modulus profile difference is at least c_n η for all sufficiently large m. The upper estimate therefore also forces the deficit to be at least c'_n η²m^s for this family. This proves sharpness.
