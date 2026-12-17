# Second retuning of the scalar Artin mesh: fifth-order gain, seventh-order accuracy

Use the mass-coordinate notation of the [fine-mesh uniqueness proof](https://github.com/eliottcassidy2000/math/blob/365cadc0b30e4a45a0345f4135a7478edd1a5b2a/research/artin-fine-adaptive-mesh-unique-equilibrium-and-uniform-bin-profile.md): total mass J, width scale s=J/R, log-slope b=(log H′)′, and μ=J⁻¹∫b. Suppose the fixed positive decreasing envelope is C⁶. The [first retuning](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4201f4dbec5ef2392d8268cae82c1bce92607d24/research/artin-adaptive-bin-envelope-third-order-optimal-mesh.md) already captures the fourth coefficient. A second correction gives an explicit mesh whose **cost is within O(R⁻⁷) of the true minimum**.

Define v(t)=μ−b(t) and
```
w(t) = −2μ b(t) + 13 b(t)²/8 − b′(t)/4.
t_0 = 0,
t_(i+1) = t_i + s + s² v(t_i) + s³ [w(t_i)+κ].
```
Choose the single constant κ by requiring t_R=J. This is a scalar shooting equation. There is a bounded unique choice for large R: t_R at κ=0 differs from J by O(s²) using ∫v=0, and its derivative in κ is R s³(1+O(s)) on each bounded κ interval, by differentiating the recurrence.

## Why the next correction is w

With cell cost C(t,u), write q=C_u and c=b′/3+7b²/12. Then q=2u+3bu²+4cu³+O(u⁴). The node equation is q(t+u,u_next)−q(t,u)=C_t(t+u,u_next). Inserting the shooting ansatz and comparing orders s³ and s⁴ gives
```
2v′+3b′ = b′,
b′v + b″/2 + 2w′ +6(bv)′+4c′ = 3b′v+b″+c′.
```
The first holds by definition and the second becomes 2w′=(−4μ+13b/2)b′−b″/2, as claimed. The constants in w do not affect this equation. Smoothness makes the remaining nodal residual O(s⁵) uniformly. In fact q's fourth-order remainder along this smooth step function changes by O(s⁵) across a bin, so no fourth-order term is lost in differencing.

In the width variables with fixed sum, the projected gradient is the partial sum of the node residuals up to an additive constant; its sup norm is O(s⁴), hence its squared Euclidean norm is O(s⁷). The endpoint Hessian estimate in the uniqueness proof is, in width variables on the zero-sum subspace, 2I+O(s) as a quadratic form throughout the O(1/R) width region. Thus a stationary residual of this size gives squared Euclidean distance O(s⁷) and cost error O(s⁷).

## What the second retuning buys

Compare with the *first-order shooting* scheme, defined by the same recurrence with w omitted and its own closing constant. Their width differences are s³(w(t_i)−mean(w))+O(s⁴) uniformly: their cumulative node differences are O(s²), which changes the first correction by only O(s⁴); the fixed-sum equation removes the mean. Using the same Hessian and the distance estimate above gives an exact leading saving
```
first-order shooting cost − optimum = s⁵ ∫₀ᴶ (w−mean(w))² + O(s⁶).
```
This comparison names the first-order scheme; a different fourth-order-accurate mesh need not have the same fifth-order error. For inverse-square f, b and w are constant and the shooting corrections vanish. This is a scalar optimization and makes no change to the Lean arithmetic normalization.
