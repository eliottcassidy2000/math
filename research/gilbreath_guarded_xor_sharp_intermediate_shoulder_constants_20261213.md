# Sharp constants on both intermediate Airy shoulders

Combine the [Airy–Gaussian shoulder bounds](https://github.com/eliottcassidy2000/math/commit/3ec372cf21df6c4100ae47b08e8c6db64eca94c1) with the [critical-window stationary-phase constant](https://github.com/eliottcassidy2000/math/commit/b9c850cfbc2387a69e086339a1af1098de640e82), and the [two-peak phase distinction](https://github.com/eliottcassidy2000/math/commit/27ed5f988f701d703daa2f3431451e8187d81ffb). This treats the finite-word limit directly, rather than interchanging it with tails of a limiting scaling function.

Fix bias 0<p<1/2, q=1−p, b=q−p. Let P=(q+pz)^n(q−pz)^t be the signed guarded-XOR polynomial, R its coefficient absolute sum, M its true unit-circle maximum modulus, and V=pq(n−t/b²) its signed variance at zero. Near t=b²n its centered cubic phase and quartic real decay per n have limits β=2(pq)²/(3b)>0 and κ=(pq)²(1+b^(-2))/4, as computed in the critical-window proof.

**Locked intermediate shoulder.** If sqrt(n)≪V≪n^(2/3), then
```
R/b^t ~ [ (2/π) sqrt(12β/π) · 2^(-1/4) Γ(3/4) ] sqrt(n)/V^(3/4).
```
**Unlocked shoulder.** If D=−V and sqrt(n)≪D≪n, then
```
R/M ~ [(4/π) sqrt(3β/(2 sqrt(κ)))] (n/D)^(1/4).
```
The first formula is relative to the phase-zero floor; the second is relative to the actual moving maximum.

## Locked side

Normalize P by b^t, subtract the linear phase, put angle v/sqrt(V), and write x=(k−μ)/(n/V), where μ is the phase slope at zero. The amplitude tends to exp(−v²/2) on bounded v-intervals because n/V²→0. The phase, divided by L=n/V^(3/2)→∞, tends with derivatives to βv³−xv. We use the exact moving phase for stationary-phase evaluation; the omitted terms need only be small in this scaled sense. On any compact positive x-window the two stationary points approach ±sqrt(x/(3β)); the scaled Hessian has magnitude 6βv. They contribute one cosine with conjugate phases. Riemann averaging is valid since L/(n/V)=1/sqrt(V)→0, and the derivative of the stationary phase in x is bounded away from zero in units of L. The mean of its absolute value is 2/π.

The same Gaussian modulus bound as in the shoulder lemma gives squared coefficient mass O(V^(-1/2)). Centered derivative Parseval gives second moment O((n/V)^2 V^(-1/2)), since the typical phase derivative is O(n/V) and the modulus derivative O(sqrt(V)) is no larger. Weighted Cauchy–Schwarz then controls the normalized absolute mass outside a compact x-window by O(B^(-1/2)), and a window of width ε by O(sqrt(ε)). A compact negative x-window has no stationary point. On the positive window change variable x=3βv² in the stationary amplitude. The resulting coefficient integral is (2/π)sqrt(12β/π) times ∫_0^∞ v^(1/2)e^(−v²/2)dv, which is 2^(-1/4)Γ(3/4). Together with the coefficient scale V^(-1/2)L^(-1/2) and index scale n/V this is the first formula.

## Unlocked side

The maxima are at ±θ*, with θ*~sqrt(D/(4κn)). Normalize by M and center at the common phase slope μ* at the peaks. The modulus drops quadratically with curvature −2D(1+o(1)); the phase curvature at the positive peak is 3βsqrt(nD)/sqrt(κ)(1+o(1)). These follow by differentiating the exact real log in y=2pq(1−cos θ), or its local expansion D θ²/2−κn θ⁴. Taylor errors and their derivatives are relatively small uniformly because D/n→0.

Set θ=θ*+v/sqrt(D), x=(k−μ*)/sqrt(n), L=sqrt(n/D), and C=3β/sqrt(κ). The normalized amplitude tends locally to exp(−v²), and the phase relative to its peak and linear term is L(Cv²/2−xv+o(1)) with derivatives, since sqrt(n)/D→0. On bounded x-windows one stationary point per peak approaches v=x/C on the positive peak, and the negative peak supplies the conjugate. The exact phase is retained in the cosine. Its x derivative includes the carrier −θ*sqrt(n) of order sqrt(D); the stationary-envelope phase contributes only O(L) there. Since L/sqrt(D)→0, this cosine averages to its absolute mean 2/π even if a fixed noncritical model at a rational peak would retain a residue phase. The mesh resolves it: sqrt(D)/sqrt(n)→0.

For tail control, use squared mass O(D^(-1/2)) and centered second moment O(nD^(-1/2)) from the Gaussian two-peak estimates. Weighted Cauchy–Schwarz gives negligible scaled mass outside widening compact x-windows. The stationary amplitude of two conjugate peaks is 2 exp(−(x/C)^2)/sqrt(2π C). Integrating it, then multiplying by 2/π, gives (4/π)sqrt(C/2). The coefficient scale D^(-1/2)L^(-1/2) and the index scale sqrt(n) give the prefactor (n/D)^(1/4), proving the second formula.

For both local stationary computations, smooth fixed v cutoffs can be taken first. The remaining near-peak range is nonstationary beyond a sufficiently large fixed cutoff for bounded x, with phase derivative bounded below in units of L and monotone on finitely many pieces; its Gaussian amplitude has bounded variation. It contributes O(L^(-1)) before the coordinate-change factor. Off the near-peak region the quartic or two-peak modulus bounds give the required uniform decay. The two formulas are separate asymptotic regimes, not limits at their endpoints.
