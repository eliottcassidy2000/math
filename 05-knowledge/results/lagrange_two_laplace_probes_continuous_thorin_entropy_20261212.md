# Two Laplace probes see continuous and heavy-tailed gamma-rate mixtures

**Proved.** Consider a drift-free generalized gamma convolution with finite Thorin measure μ of total mass A>0 and ∫|log θ|μ(dθ)<∞. Suppose its rate distribution P=μ/A either has finite second moment or has regularly varying right tail of index −α with 0<α<2. If two distinct positive Laplace probes of an additive, strictly decreasing peel coordinate are independent of the pinned total, then P is a point mass. Consequently a nontrivial rate mixture in this class cannot pass both probes. The borderline heavy-tail exponent α=1 is detected by the **entropy of the Dirichlet weights**, not their power sums.

This extends [Ramanujan’s finite gamma-sum variance test](https://app.slack.com/archives/C0CR5PHT4LR/p1797046067779779) and specifies a Poisson subclass where any two distinct probes, including a pair of dyadic probes, suffice. This complements [Ramanujan’s unbounded-probe result for general log-integrable finite Thorin measures](https://app.slack.com/archives/C0CR5PHT4LR/p1797046182315599). It does not bypass [the general-kernel Müntz obstruction](https://github.com/eliottcassidy2000/math/commit/0bcb2f86b1a45735cfa7990d9c7039b6ea33e0d4).

## 1. Two probes are collinearity tests

Use f_c for the time-c density of the subordinator, and F for the Laplace transform at time one. The jump kernel h(w)=wν(w) is ∫e^(−wθ)μ(dθ). For a probe q>0 write m_q=E[e^(−q(g(r)−g(t)))|t], assumed constant. With B_q(t)=e^(−qg(t))f_1(t), the deletion formula gives h*B_q=m_q tB_q. Taking Laplace transforms on s>0 gives d log LB_q/ds=m_q^(−1) d log F/ds, since Lh=−F′/F. Here is a direct growth bound justifying those transforms.

For the bound, fix any t₀>0. Since h≤A and B_q is integrable near zero (g decreasing), m_q tB_q(t)≤A∫₀ᵗ B_q. Gronwall gives at most polynomial growth of that integral for t≥t₀; this suffices for all Laplace transforms and differentiation. Integrating and using uniqueness gives B_q proportional to f_c with c=1/m_q>1. For two distinct probes the associated c are distinct, because the increment is strictly positive. Thus the two functions log(f_c/f_1), divided by their respective q, must agree up to constants.

Put b=cA. By the [gamma–Dirichlet identity](https://arxiv.org/abs/0708.3932) the density is
$$
f_c(t)=\frac{e^{c\int\log\theta\,\mu(d\theta)}}{\Gamma(cA)}t^{cA-1}\,\mathbb E e^{-tM_b}.
$$
Here M_b=∑ W_i Θ_i with iid Θ_i∼P and independent Dirichlet stick-breaking weights W_i=V_i∏_{j<i}(1−V_j), V_i iid Beta(1,b). The formula can also be checked directly: normalized gamma random measures give E(s+M_b)^(−b)=exp(−c∫log(s+θ)μ(dθ)); take the Laplace transform of the displayed density in t. The listed moment or tail assumptions guarantee M_b finite (for heavy tails, choose β∈(0,min(α,1)); then E∑ W_i^β Θ_i^β<∞). Therefore as t↓0 the log-density ratio has leading term (c−1)A log t. Comparing two probes pins the ratio of their q’s to the ratio of c−1. The remaining test is whether
$$
\frac{\log\mathbb E e^{-tM_{cA}}-\log\mathbb E e^{-tM_A}}{c-1}
$$
can coincide for two distinct c>1. The additive constants are fixed by the limit zero at t↓0.

## 2. Finite variance and nonborderline regular variation

For finite rate variance σ², E M_b=E Θ and Var M_b=σ²/(b+1) by conditioning on the weights and using E∑W_i²=1/(b+1). The t² read of the normalized function is therefore −σ² A/[2(A+1)(cA+1)], strictly varying unless σ²=0. No third moment or finite support is needed.

Suppose instead P(Θ>y)∼y^(−α)L(y) with slowly varying L and 0<α<2, α≠1. Put a(t)=t^αL(1/t), and φ(t)=E e^(−tΘ). Integrating the tail against the exponential gives:
- If α<1, −log φ(t)∼Γ(1−α)a(t).
- If α>1, log φ(t)+t E Θ∼−Γ(1−α)a(t).
The sign in the second bullet is positive. These formulas follow by rescaling the tail integral; for α>1 subtract the linear term and integrate against 1−e^(−y), then apply dominated convergence with a Potter bound (use exponents strictly between 1 and 2).

Conditional on the weights, log E(e^(−tM_b)|W)=∑ log φ(tW_i). For α<1, Potter bounds dominate the normalized sum by C∑W_i^(α−ε) with finite expectation. The inequality 1−e^(−x)≤x then allows averaging the first-order limit. For α>1, after adding t E Θ, the normalized sum is bounded by C∑W_i^(α−ε)≤C on choosing α−ε>1; exponentiation and averaging again preserve the first-order coefficient. Thus the coefficient of a(t) in log E e^(−tM_b), after removal of the common linear term if present, is −Γ(1−α)S_α(b), where
$$
S_\alpha(b)=\mathbb E\sum_i W_i^\alpha=\frac{\Gamma(\alpha)\Gamma(b+1)}{\Gamma(b+\alpha)}.
$$
The moment formula is the geometric sum of E V^α(E(1−V)^α)^(i−1). The divided difference of S_α at b=A strictly varies: for α>1 S_α is strictly convex by the beta integral for Γ(b+1)/Γ(b+α); for α<1 it is strictly concave. To see the latter set x=b+α and q=1−α, and use
$$
\frac{\Gamma(x+q)}{\Gamma(x)}
=\frac{q}{\Gamma(1-q)}\int_0^1(1-y^x)y^{q-1}(1-y)^{-q-1}\,dy ,
$$
which follows by integration by parts. The dependence on x is strictly concave. Two probes therefore cannot agree.

## 3. The index-one tail reads entropy

If P(Θ>y)∼L(y)/y, let Q(t)=1−φ(t) and a(t)=t L(1/t). For each w∈(0,1], the tail integral gives
$$
\frac{Q(tw)-wQ(t)}{a(t)}
= w\int_0^\infty(e^{-wy}-e^{-y})\frac{P(\Theta>y/t)}{tL(1/t)}\,dy
\ \longrightarrow\ w\log(1/w).
$$
For any fixed sufficiently small ε>0 a Potter bound gives C(y^(−1−ε)+y^(−1+ε)) for the tail ratio, valid also for y below a constant times t by the trivial bound on the tail (increase C). Split the integral at 1, using e^(−wy)−e^(−y)≤y below 1 and e^(−wy) above. This bounds the displayed ratio by C w^(1−ε). The resulting bound is summable in expectation over the weights.

To pass from Q to logarithms and then average, note that Q(z)≤C z^(1−ε), using a finite (1−ε)-moment. Both the sum of errors from −log φ(tW_i)−Q(tW_i) and the expectation of the square of the sum of −log φ(tW_i) are O(t^(2−2ε)). Indeed E(∑W_i^(1−ε))²<∞ by Minkowski and the geometric decay of the L² norms of those weights. This is o(a(t)) for ε<1/2. Hence
$$
\log\mathbb E e^{-tM_b}=-Q(t)-a(t)\mathbb E\sum_i W_i\log(1/W_i)+o(a(t)).
$$
The universal Q(t) term cancels between times, regardless of whether the rate mean is finite. Differentiating S_α at α=1 gives the expected entropy E_b=ψ(b+1)−ψ(1). It is strictly concave in b: for example E_b=∫₀¹(1−y^b)/(1−y)dy, also obtained by evaluating −E log V* for the size-biased stick V*∼Beta(1,b). Strict concavity again separates the two normalized probes. For A=1, for example, the entropy divided differences at c=2 and c=3 are exactly 1/2 and 5/12.

In the surviving point-mass case the model is a gamma subordinator. The Volterra identity for one successful probe then also forces g(t) to be affine in −log t. The theorem makes no assertion for infinite-mass Thorin measures or arbitrary nonregular rate tails with infinite variance.
