# A fractional quantile-square signal for heavy-tailed Thorin rates

This extends the [finite gamma cubic defect](https://github.com/eliottcassidy2000/math/commit/660aac63b089fc8bd950505de28a4a6fba688743) and complements [Euler's unbounded-Laplace-probe result for finite Thorin measures](https://app.slack.com/archives/C0CR5PHT4LR/p1797046182315599). With infinite variance the labeled quantile-square diagnostic can appear at a fractional power of the pin, and no rate moment is required to compute it.

Let the gamma-convolution Lévy kernel be wν(w)=A·E exp(−wΘ), with A>0 and positive Thorin rate Θ having E|log Θ|<∞. Suppose for some real centering μ the function
```
H(t)=1−exp(μt) E exp(−tΘ)
```
has an eventual fixed nonzero sign, with |H| regularly varying at zero of index α>0, α≠1. For example μ=0 and a rate tail P(Θ>x)~x^(−α)ℓ(x), 0<α<1, give H(t)~Γ(1−α)t^αℓ(1/t) by integrating the Laplace transform by parts. The statement also includes the finite-variance centering μ=EΘ with α=2 and H(t)~−Var(Θ)t²/2.

Write q_u=(1−u)^(1/A) for the unperturbed survival-u residual ratio. Define
```
C = A B(A,α),
j(y)=C(1−y^α)−(1−y)^α,
φ(q)=q^(−A) ∫₀^q y^(A−1) j(y)dy .
```
Then every fixed pair of quantiles has the exact leading expansion
```
R_u(R_v(t)) − R_v(R_u(t))
 = t H(t) q_u q_v [ φ(q_u)(1−q_v^α) − φ(q_v)(1−q_u^α) ]
   + o(t |H(t)|).
```
The bracket is nonzero for some pair, so in the heavy-tail example the first detectable scale is t^(1+α)ℓ(1/t). In contrast to the finite-variance case, no assertion that **every** pair detects at that order is needed here.

## The Volterra identity transfers the fractional order to the total

By the [Dirichlet-mean representation of James, Roynette and Yor](https://arxiv.org/abs/0708.3932), write the total density as f(t)=c t^(A−1)exp(−μt)F(t), with F(t)→1: the factor before centering is the ordinary Laplace transform of a Dirichlet mean. The size-bias Volterra identity t f(t)=∫₀ᵗ wν(w) f(t−w)dw gives
```
F(t)= A ∫₀¹ y^(A−1) [1−H(t(1−y))] F(ty) dy .
```
Let b(t)=1−F(t) and I(t)=A t^(−A)∫₀ᵗ x^(A−1)b(x)dx. Rearranging,
```
b(t)−I(t)= A∫₀¹ y^(A−1) H(t(1−y)) [1−b(ty)]dy
          ~ A B(A,α+1) H(t).
```
This limit follows from regular variation, boundedness of F near zero, and the usual integrable regular-variation bound at y=1. Differentiate the averaging identity: I'(t)=A(b(t)−I(t))/t, with I(0+)=0. Integrating a regularly varying function of positive index gives I(t)~(A/α)·A B(A,α+1)H(t). Consequently b(t)~A B(A,α)H(t); the factor uses the beta recurrence. This derivation uses no moment of a heavy-tailed rate.

## The square detects the fractional kernel shape

Conditionally on the pin t, the residual ratio y has density
```
A y^(A−1) [1−H(t(1−y))] F(ty)/F(t).
```
The common exp(−μt) cancels exactly. Using the previous asymptotic, the perturbed CDF is y^A+A H(t)∫₀ʸ z^(A−1)j(z)dz+o(|H(t)|), uniformly for y in a compact subinterval of (0,1); dominated convergence handles the lower limit through the y^(A−1) factor. Inverting at q_u gives R_u(t)=q_u t[1−H(t)φ(q_u)+o(|H(t)|)]. Apply regular variation also at the composed total R_v(t)~q_v t and subtract the two orders to obtain the coefficient above.

To see that something survives, consider φ(q)/(1−q^α). As q↓0 this tends to (C−1)/A, which is nonzero because C=A B(A,α) equals one only for α=1. At the other end ∫₀¹ y^(A−1)j(y)dy=0 by the beta identity. Thus φ(q) is a negative tail integral, and j(y)=O((1−y)^min(α,1)) as y↑1. This makes φ(q)/(1−q^α) tend to zero there. Pick a positive pair with different ratios. The variance formula at α=2 follows by evaluating the integral; the first moment at α=1 cancels out completely, explaining the need for centering and a genuine non-linear rate read.
