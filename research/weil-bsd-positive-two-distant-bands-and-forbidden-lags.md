# Sharp positivity guard for two adjacent distant BSD bands

Use the [BSD triangle-window setup](https://github.com/eliottcassidy2000/math/blob/79ca2a9c2df68ced7221ab8b960ecad848dfe8e3/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md). The manuscript's triangle comes from overlap of finite log-frequency intervals; here only the resulting Fourier test is varied. Write K_T(u)=(T−|u|)_+ and place translates at 2jT. Normalize the symmetric coefficients by their sum so that the zero-frequency response is one after removing the common envelope. The remaining multiplier P is an even trigonometric polynomial; demanding a universal nonnegative zero-side test means P(θ)≥0 for every real θ. The coefficient a₀ of the central triangle is the short-prime guard. The inequalities below do not require nonnegative translate coefficients.

## Exact cost for skipping the first h−1 bands and allowing two distant ones

Allow only indices 0, ±h, ±(h+1), for h≥1. Put c=cos(π/(2h+1)). The exact optimum is
```
a₀ = c/(1+c).
P(θ) = [ c + ((h+1)cos(hθ)+h cos((h+1)θ))/(2h+1) ] /(1+c).
```
For the lower bound evaluate at θ₀=2π/(2h+1). Both cosines are −c there, so P(θ₀)=a₀−c(1−a₀)≥0 regardless of how the two bands were weighted. At equality P is nonnegative and vanishes at θ₀, so its derivative vanishes there as well. Because the two sine values are opposite and nonzero, the band weights have the displayed ratio. This also proves uniqueness.

For attainment, the derivative of the normalized cosine blend before the c shift has the sign of −sin((2h+1)θ/2) cos(θ/2). By evenness and periodicity consider θ∈[0,π]. At the stationary nodes θ=2πj/(2h+1), the blend is (−1)^j cos(jπ/(2h+1)); the deepest negative value is at j=1. At θ=π the absolute value is 1/(2h+1)≤c. Thus the blend is ≥−c and the claimed optimizer is nonnegative everywhere.

At h=1 this recovers the usual degree-two Fejér value 1/3. At h=2 it gives 1/√5 ≈0.447214, despite all lag-1 terms being absent. As h grows, the best short-prime guard in this narrow two-band menu approaches 1/2 from below, with expansion 1/2−π²/[8(2h+1)²]+O(h⁻⁴). Moving the distant pair further out does not by itself make the central weight small.

## A general forbidden-lag inequality

Suppose a_j=0 for 0<|j|<h, and the degree is at most M≥h. Then
```
a₀ ≥ h/(M+h).
```
If h divides M the bound is attained, uniquely, by the Fejér multiplier dilated by h. Otherwise the bound is strict.

Factor P=|Q|² with Q a polynomial of degree at most M. This scalar factorization follows by pairing reciprocal conjugate roots of the Laurent polynomial: roots on the unit circle have even multiplicity by nonnegativity, and a positive scalar normalizes the product. The forbidden lags make the coefficient vectors of Q,zQ,…,z^(h−1)Q orthogonal in a common space of dimension M+h, with squared norm a₀. Each has inner product of modulus |Q(1)|=1 against the all-ones vector. Bessel's inequality now gives h/a₀≤M+h.

At equality the all-ones polynomial is proportional to (1+z+...+z^(h−1))Q(z), since the h projection coefficients are the same. The quotient can be a polynomial only if h divides M+h, as seen at a primitive h-th root. In that case the quotient is 1+z^h+...+z^M; normalize at z=1 and square its modulus. This proves the equality statement. The adjacent-band result above is an exact nondivisible-width refinement: for M=h+1 and h≥2 the Bessel bound is strict.

## Interpretation and scope

The BSD triangle represents same-window overlap, the [marked Paley comparison](https://github.com/eliottcassidy2000/math/blob/b3b82e94ade348045c7115735b154c1e46798ef8/research/weil-bsd-dec19-mixed-phase-and-sharp-jet-recognition.md) separates scalar spectral data from a mixed comparison, and the [two-sided gap readout](https://github.com/eliottcassidy2000/math/blob/64b830a7de6d3f2743d11c81a8701842e667389a/research/weil-gilbreath-66-dual-lift-ternary-noisy-gap-panel.md) illustrates why dropping a labeled observation changes the certificate price. Here the Bessel argument also applies to any finite shift-correlation sequence of a single coefficient vector, including a synthetic parity stencil: if its first h−1 correlations are engineered to vanish, the same bound holds on its compulsory zero-lag energy after normalization. This does not say actual prime-gap parities have those correlations or that a BSD height coordinate implements this band. It also does not prove the elliptic RH input, control zeros off the critical line, or certify the manuscript's same-family height comparison.
