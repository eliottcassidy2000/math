# Shrinking endpoint windows for symmetric Fermat gap probes

**Status:** PROVED finite-field asymptotic. December 10, 2026. This is a local residue-count statement, not an integer or primality conclusion.

Use the [four-trace law](fermat_gap_symmetric_triple_joint_sato_tate_weil_20261210.md) and its notation. For p≡1 mod 8, choose t uniformly away from 0,±1,±2 in any fixed class of the five signs χ(t), χ(t±1), χ(t±2). Write X_p=(8N₃(at)−p)/√p. As p→∞, let δ=δ(p)→0 with √p δ⁶→∞. Then uniformly over the 32 sign classes,
```
P(X_p ≥ 10−δ) ~ P(X_p ≤ −10+δ) ~ δ⁶ / (11520 · 2^(3/2) · π²).
```
In particular δ=p^(−1/12+η) works for any fixed 0<η<1/12. This is a sufficient resolution scale, not a claim of optimality or of an asymptotic at δ≈p^−1/12. Naively comparing the global box discrepancy p^−1/10 with the endpoint mass δ⁶ would already lose relative control for δ below p^−1/60, even before approximating the curved boundary by boxes.

## Localized characters at the edge

Write the four normalized deviations as 2cos θ_i, 0≤θ_i≤π, and take w=(2,1,1,1). The upper deficit of the trace sum is
```
D(θ)=Σ 2w_i(1−cos θ_i).
```
For fixed ε∈(0,1/4), sandwich the event D≤δ by smooth functions F_±=ψ_±(D/δ). Choose ψ_− equal to one through 1−ε and zero at and above 1, and ψ_+ equal to one through 1 and zero at and above 1+ε, with 0≤ψ_±≤1. For the following estimates take δ sufficiently small. Set L=√δ. Each F is supported in |θ_i|≤C L on the fundamental cube [−π,π]^4. Under θ=L u the derivatives of F(Lu) of mixed total order j are O_j(ε^−j), uniformly on a common compact support. This follows by differentiating (1−cos(Lu))/L²; no angular derivative introduces a negative power of L after rescaling.

The orthonormal product Chebyshev coefficient c_k of F in the product Sato–Tate law is, up to the fixed constant (2/π)^4, the integral on [0,π]^4 of
```
F(θ) ∏ sin θ_i sin((k_i+1)θ_i).
```
The function F(θ)∏ sin θ_i is odd separately in each coordinate. Extend the integral to [−π,π]^4 (equivalently take its corresponding Fourier coefficient). On rescaling by L this gives a factor L⁴ from the four sine amplitudes and L⁴ from volume. Integrating by parts three times in each coordinate for which L(k_i+1)>1, and using the direct bound on the other coordinates, yields
```
|c_k| ≪ ε^−12 L⁸ ∏ (1 + L(k_i+1))^−3.
```
There are no boundary terms because the extended function has compact support away from the endpoints of the fundamental cube. Therefore ∑_k |c_k|∏(k_i+1)≪ε^−12: each one-dimensional weighted sum is O(L^−2). This is the cancellation absent from global box estimates, and the same bound ensures absolute uniform convergence of the character expansion.

By the [marked simultaneous moment estimate](fermat_gap_symmetric_triple_joint_sato_tate_weil_20261210.md), derived using [the compact-support trace bound](https://web.math.princeton.edu/~nmk/mellin246.pdf#page=32), the expectation of each F differs from its Sato–Tate expectation by O(ε^−12/√p). The limiting-law density calculation from the four-trace note, or integration of the four deficit densities u^(1/2)(1+O(u))/π with the appropriate first-coordinate weight, gives the stated constant with relative error O(δ) for the exact cutoff. The upper and lower smoothing give the relative error O(ε+δ), plus absolute error O(ε^−12/√p). Optimizing ε when √p δ⁶ tends to infinity gives relative error O(δ + (√p δ⁶)^−1/13). Replacing the trace sum by X_p introduces at most a shift O(p^−1/2) of the cutoff, hence an additional O(1/(δ√p)) relative term. To treat the lower edge reflect every θ_i about π/2; this changes character signs, not the estimates.

The [depth-sensitive torsion orbit discussion](https://github.com/eliottcassidy2000/math/commit/9e334dd6578a99a3528a4295c534135ac3f161f1) motivates tracking the effective resolution instead of the nominal register. The theorem here conditions only on the five fixed square signs. If an additional detector supplies a uniform mixed-character error bound of the shape A_p∏(k_i+1), exactly the same localized argument works in any shrinking window with A_p=o(δ⁶), provided the total root correction remains negligible at that scale.
