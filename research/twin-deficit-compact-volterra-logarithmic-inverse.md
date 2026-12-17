# A compact Volterra window with sharp logarithmic inverse loss

[Fixed fractional tapers](https://github.com/eliottcassidy2000/math/blob/15ea9414a4e68fac3d5980c12add199b0be19e33/research/littlewood-hardy-littlewood-compact-fractional-window.md) have any fixed derivative loss β>0. Mixing the gamma shapes all the way down to zero produces a single finite causal window with only logarithmic loss. The underlying untruncated transform is the classical [Volterra-function transform, Garrappa and Mainardi](https://arxiv.org/abs/1610.01491). The compact cut, its positive correction, and the count inverse are established below.

Fix c>1 and H>0. For u>0 define
```
K(u) = exp(−cu) ∫_0^∞ u^(b−1)/Γ(b) db,
G(t) = ∫_0^H K(u) f(t−u) du,
f(t)=A(exp(t))/V(exp(t))−1.
```
Here A is the twin count and V its Hardy–Littlewood main term, as in the [board equivalence](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md). Local integrability, including at zero, follows from total kernel mass 1/log c. Substitute gamma Laplace integrals and integrate over b to obtain `Khat(z)=1/log(c+z)` on Re z>1−c, with the principal logarithm.

**Result.** G(t)→0 is equivalent to the Hardy–Littlewood triangle-deficit bound. If the error is bounded by ε on a measured log history [t−L,t+1], then for all late t with E small,
```
|f(t)| ≤ C E log(e/E),  E = ε + B exp(−κL),
```
where B bounds the older observation, 0<κ<c−1 is fixed, and the constant depends on c,H,κ. For actual counts B=O(1+t²) with a fixed extension by zero at the initial end. The exponent-free logarithmic loss is sharp in the monotone count class. The lossless O(ε) bound fails for any atom-free L¹ kernel on a fixed finite log interval in that class.

## Positive delayed correction for the compact cut

Let A_c be the causal logarithmic operator with symbol log(c+z). Its action on smooth tests is
```
A_c h(t) = log(c) h(t) + ∫_0^∞ exp(−cu) [h(t)−h(t−u)] du/u.
```
The Laplace identity under this integral follows by differentiating in z and taking z=0. Put T=K·1_(H,∞), J=K−T. The weighted total variation of T is finite for any κ<c−1: integrate the gamma derivative bound |K'|≤∫ (c+|b−1|/H)exp(−cu)u^(b−1)/Γ(b) db on u≥H, and count the jump K(H). Thus R=A_c T is an integrable function, also with weight exp(κu), by the translation-difference estimate O(u) for small u. It vanishes below H. Above H, A_c K=δ₀ implies the formula
```
R(t) = −A_c J(t) = ∫_(t−H)^t exp(−cu) K(t−u) du/u ≥ 0.
```
There is no point mass at H because R is integrable. Its weighted mass is `log(c−κ)∫_H^∞ e^(κu) K(u)du < 1`, from the transform of T and that of the full K. Therefore M=Σ_(j≥0) R^{*j} is a finite positive measure with the same exponential moment, and in distributions f=M*A_c G. Also `log(c+iω) Jhat(iω)=1−Rhat(iω)`; the right side stays between 1−||R||₁ and 1+||R||₁ in magnitude. The compact window consequently has no blind modes and its response is exactly of order 1/log(e+|ω|).

## Stable inverse and sharpness

For a smooth mean-one bump η_δ of width δ≤1 on either side of zero, `||A_c η_δ||_(L¹_κ) ≤ O(log(e/δ))`: use weighted translation difference O(u/δ) for 0<u<δ and the bounded norm of each translate before integration against exp(−cu)/u for u≥δ. Convolution with M preserves the bound up to a constant. An adjacent forward or backward average of f is therefore O(E log(e/δ)). Monotonicity of A and bounded logarithmic derivative of V(exp(t)) give opposite inequalities, with additional O(δ) when errors are small. Taking δ=E proves the estimate. For the asymptotic implication either select growing L comparable to log t, or use the exponential tail and eventual smallness of G. The converse uses compact support and integrability.

Sharpness: for arbitrarily high frequency ω take f(t)=d cos(ωt)/ω for fixed sufficiently small d>0. The continuous model V(exp(t))(1+f(t)) is increasing and increments by less than one per unit X eventually. Flooring at integer X and holding constant between integers changes normalized values, and any fixed-window read, by O(1/V(X)) sufficiently late. Before rounding, the count amplitude is d/ω, whereas the read amplitude is Θ(1/(ω log ω)), which realizes the logarithmic loss. In the same construction with any fixed L¹ compact window, the observation amplitude is (d/ω)|Jhat(iω)|=o(1/ω) by the Riemann–Lebesgue lemma, giving the stated obstruction to a uniform lossless inverse even with integer counts. These are synthetic counting models.

Finally the weight on an individual twin start is bounded: unfold G against the count, so each start p gets the integral of `K(u)/V(exp(t−u))` over `0≤u≤min(H,t−log p)`. It is O(1/V(exp(t))) for late t, and tends to zero as p approaches exp(t). The singularity belongs to the cumulative window, not to an individual twin-start weight. No estimate of G for actual twins is asserted.

[Exact discrete analogue](checks/twin-volterra-positive-tail-discrete-analogue.js): 2,976 rational identities verify positivity after truncation in the power-series model. The continuous theorem has the separate analytic proof above.
