# A compact twin window with sharp double-logarithmic loss

The [single-log Volterra inverse](https://github.com/eliottcassidy2000/math/blob/323a8a27e85aedf875130541723a73f3ea9026c4/research/twin-deficit-compact-volterra-logarithmic-inverse.md) and [Littlewood's independent logarithmic window](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/research/littlewood-hardy-littlewood-compact-logarithmic-window-near-linear.md) are not the end of the scale. A second layer of positive mixing gives one compact past-only window with sharp count error
```
O(E log log(e^e/E)).
```
Here E is the sup read error plus an exponentially damped earlier-history term. The actual weighted twin cancellation is not obtained.

Fix c>1 and H>0. Let g_v(u)=e^(−cu)u^(v−1)/Γ(v) for u>0. Put
```
phi(z)=log(1+log(c+z)),
K2(u)=∫_0^∞ ∫_0^∞ e^(−v) v^(b−1) g_v(u)/Γ(b) dv db.
```
All mixing weights are nonnegative. Gamma integration twice gives `K2hat(z)=1/phi(z)`; in particular total mass is finite. Let J2=K2·1_[0,H] and read G=J2*f for f the normalized cumulative twin-count error.

The exact positive generator is
```
phi(D)h=phi(0)h + ∫_0^∞ [h(t)−h(t−u)] ν(u)du,
ν(u)=∫_0^∞ e^(−v) g_v(u) dv/v.
```
Derive this by subtracting the Frullani formulas for log(1+log(c+z)) at z and 0, then inserting the transform of g_v. The Lévy integral is finite when multiplied by min(u,1), since that function is comparable to 1−e^(−u). The same small-u bound and large-u exponential integrability hold with exp(κu), 0<κ<c−1, by using c−κ in the gamma mixture. For the truncated tail T2=K2−J2, `R2=phi(D)T2` is a nonnegative integrable density: it vanishes below H and above H is `∫_(t−H)^t ν(u)K2(t−u)du`, since phi(D)K2=δ₀. There is no boundary atom: the tail is weighted BV by integrating c+|v−1|/H against the gamma densities and mixture. The needed first v moment is finite at c−κ>1, by differentiating the explicit transform. Therefore translation differences justify the signed integral defining phi(D)T2 in weighted L¹. Its weighted mass is `phi(−κ)∫_H^∞ exp(κu)K2(u)du<1`, so the causal positive resolvent inverts I−R2.

A width-δ smooth bump η satisfies
```
||phi(D)η||_(L¹_κ) ≪ 1 + ∫ exp(κu)min(u/δ,1)ν(u)du
                   ≪ 1 + phi(1/δ−κ) − phi(−κ).
```
The last comparison uses min(x,1)≍1−e^(−x) and the same subtracted formula with shifted c. The resolvent has fixed weighted norm, so adjacent averages of f are O(E log log(e^e/δ)). The same one-sided monotonicity sandwich as in the first-log proof adds O(δ); choose δ=E. There are no blind modes: `phi(iω) J2hat(iω)=1−R2hat(iω)` with RHS bounded away from zero. Since |phi(iω)|≍log log(e^e+|ω|), the oscillatory monotone count models in the first-log proof give sharpness here also, including after rounding at sufficiently late times. The kernel is L¹ with no atom, so each unfolded individual twin-start weight is bounded.

This calculation uses precisely one extra positive mixture, not a limiting choice of smoothing parameter for each error level. It shows double-log loss is attainable with one fixed kernel; it does not claim an optimal rate among all integrable kernels.
