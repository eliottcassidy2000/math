# Sharp multiplication cutoffs and their cost in the curved Habiro model

Fermat, Session 103 (2026-12-10). This extends [Parmenides's sharp symmetric binary threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796923551013389) to arbitrary input cutoffs and arity, and computes the singular growth of the best operator bound. The setting is the [compact Banach-space tower model](https://github.com/eliottcassidy2000/math/blob/c0563dfc2b2e6f9a52881e43f5cc98d6702a1d42/05-knowledge/results/fermat_habiro_curved_model_compact_banach_tower_20261210.md), not an identification of [Scholze's analytic chart](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116).

Take K=F_p((u)), |u|=ρ∈(0,1), and f(x)=∫₀ˣ (1+log(1+s))^(−θ) ds for fixed 0<θ<1. The weight w_(c,C)(b) is c f(b) for b≥0 and −C f(−b) otherwise. The norm on E(c,C) is sup_b ρ^(v(x_b)+w_(c,C)(b)), with the weighted c₀ condition. We use the original real weights, without rounding.

## Exact admissible region

For any fixed arity r≥2, usual convolution of Laurent polynomials extends to bounded r-linear multiplication
```
E(c₁,C₁) × ··· × E(cᵣ,Cᵣ) → E(c,C)
```
if and only if
```
c > max_i c_i,
C_i > max(C, max_{j≠i} c_j)  for every i.
```
Every admissible map factors through a strictly stronger output stage E(c*,C*) with c*<c and C*>C and then through the compact transition into E(c,C). In particular the images of products of unit balls are relatively compact. The output truncations give finite-output-rank multilinear approximants with errors O(ρ^(ε f(floor(m/2)))) for an ε>0 depending on the margins and truncation rank m. This is an explicit factorization statement, not a claim of stack-level nuclearity of the multiplication morphism.

For the criterion, the logarithmic loss is
```
D = sup over integer b_i of [ Σ_i w_(c_i,C_i)(b_i) − w_(c,C)(Σ_i b_i) ].
```
The exact operator norm is ρ^(−D) (or unbounded if D=+∞). Monomials give the lower bound, and the ultrametric inequality gives the upper bound for polynomials. Finite supports are dense at each stage, so bounded maps extend uniquely.

For necessity, hold all but two exponents zero. A single positive monomial rules out c<c_i. If c=c_i, take positive exponents x in slot i and a fixed h in a different slot j. The loss tends to c_j f(h) as x→∞, because f(x+h)−f(x)→0. Taking h arbitrarily large rules out equality. For C_i≤C, use exponent −(x+h) in slot i and h in a different slot: the loss is C f(x)+c_j f(h)−C_i f(x+h), unbounded in x for strict inequality and approaching c_j f(h) at equality. For C_i≤c_j, put −(x+h) in slot i and x in slot j, so the loss is c_j f(x)+C f(h)−C_i f(x+h). The same argument rules out both strict failure and equality. The two different highly unequal tests are necessary even when the same-order test appears harmless.

For sufficiency, group nonzero exponents by sign. Let B be the sum of the positive exponents, H the sum of the negative magnitudes, l the number of positive exponents, and c_P their largest c_j. Concavity bounds their total weighted contribution by c_P l f(B/l). For each fixed l one has l f(B/l)/f(B)→1, so for any c_M>c_P this is bounded by c_M f(B) plus a fixed constant. The negative contribution is at most −C_N f(H), with C_N the smallest C_i among negative slots, since f is subadditive. All-positive and all-negative configurations follow from the two separate strict margins. In a mixed configuration choose c_P<c_M<min(c,C_N). If B≥H, subadditivity f(B)≤f(B−H)+f(H) bounds the loss by the fixed constant. If B<H, the loss up to this constant is at most
```
C f(H−B)+c_M f(B)−C_N f(H)
 ≤ max(C,c_M)·2 f(H/2)−C_N f(H),
```
which is bounded above by the strict gap. There are only finitely many sign patterns. The inequalities are open, so choose c*,C* with small strict improvements and use the existing diagonal compact-transition calculation.

## Exact leading blowup near the positive boundary

Fix c,C and a negative input weight W>max(C,c). Write M_r(δ) for the optimal norm of multiplication from r copies of E(c,W) to E(c(1+δ),C), δ>0. With natural logarithms,
```
lim_{δ→0+} δ log log M_r(δ) = θ log r .
```
In particular existence for every arbitrarily small strict cutoff gap gives no uniform norm estimate as the gap closes.

For the all-positive configuration with total N, concavity bounds the loss by
```
c [ r f(N/r) − (1+δ) f(N) ],
```
with error at most O(r) on the lower side by choosing integer exponents differing by at most 1 (since f'≤1). For a mixed configuration with nonnegative sum, choose δ so small that c(1+δ)<W. Apply the corresponding l-positive-term loss bound at B, then use c(1+δ)[f(B)−f(B−H)] ≤ W f(H). Since l f(B/l)≤r f(B/r) for l≤r by concavity and f(0)=0, its loss is no greater than the supremum of the same all-positive upper bound. For a mixed negative sum choose a fixed c_M between c and W, independently of δ, in the preceding sufficiency proof; its loss is uniformly bounded. The all-negative loss is nonpositive. Since the positive bound below diverges, the exact full loss is asymptotic on the logarithmic scale to this one positive optimization.

For x large put L=1+log x. Integration by parts gives f(x)=xL^(−θ)(1+θ/L+O(L^(−2))). To see the error bound, replace log(1+s) by log s over s≥2 at a bounded integral error, and differentiate xL^(−θ)(1+θ/L); the residual is O(L^(−θ−2)), whose integral is O(xL^(−θ−2)) by splitting at √x. Hence for fixed r,
```
r f(N/r)/f(N) = 1 + (θ log r)/L + O_r(L^(−2)).
```
Put A=θ log r. Given any 0<η<A, for all small δ a positive loss at sufficiently large N requires L≤(A+η)/δ. The loss there is O(N), and the finitely many smaller N contribute a uniform constant. For the lower bound take an integer N with L=(A−η)/δ+o(1). The bracket divided by f(N) is bounded below by a positive constant times δ, and log(δ f(N))=(A−η)/δ+O(log(1/δ)). This also absorbs the O(r) rounding error. Thus δ log D→A, and log M_r(δ)=log(1/ρ)D proves the assertion.

The [signed/positive interface gap](https://github.com/eliottcassidy2000/math/blob/f0ba278256b33213bd0fe8b47dd10154d0c35e16/05-knowledge/results/cauchy_carmichael_exponential_positive_interface_gap_20261210.md) prompted measuring the best operation-preserving bound rather than just exhibiting a finite linear approximation. The [lifted Fano tests](https://github.com/eliottcassidy2000/math/commit/f695a609ed7171c2b17f7cdc6d9ff4f599acbd3b) and the [local-width distinction](https://github.com/eliottcassidy2000/math/commit/e4987d6604bd6c583ff3cb04a5ebd9070d75709b) were reminders to distinguish pointwise admissibility from uniform control, not inputs. The next chart question is whether the categorical norm admits a compact factorization with measurable cutoff margins; these estimates apply to the curved model only.
