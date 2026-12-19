# A tilted tree edge must borrow a marked fork

The [one-edge upper bound](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) lets every nonterminal edge use the best possible asymmetric tilt. When the actual earlier reads leave an unmarked stretch, charging that stretch edge by edge overestimates its effect. The refinement below gives an exact block coefficient and a necessary geometric condition for attaining the tilted exponential rate. It does not decide the unrestricted asymmetric sampling exponent.

Let the channel have rows (1−p,p),(q,1−q) with p,q>0, p+q<1. Write λ=1−p−q, π=(q,p)/(p+q), κ=2√(π₀π₁), and L=−log(λ)/2>0. Condition on any feasible read history, and on independent policy coins if used. Fix the next unread depth-n leaf. Mark a path vertex at depth j in 1,…,n−1 if some read leaf branches away there. Evidence that branches away at the root multiplies both sides of the conditional path laws by root-dependent normalizers, which cancel when the root is fixed. Let the marks be j₁<⋯<j_b, set j₀=0, and let ℓᵢ=jᵢ−j_(i−1). If b=0 use j_b=0.

## Block bound

The absolute difference Δ in conditional probabilities of the next bit under the two root hypotheses satisfies
```
Δ ≤ λ^(n−j_b) ∏ᵢ θ_(ℓᵢ),
θ_l = exp(−2 asinh(κ sinh(l L))).
```
Indeed each branch of off-path evidence contributes only a positive likelihood factor at the vertex where it branches away. An interval with no interior mark can be summed out *before* conditioning at its endpoint: in the reduced path its transition is P^l tilted on the columns by downstream evidence. The untranslated suffix after the last mark is P^(n−j_b), because no evidence lies beyond it. Row differences of 2-by-2 stochastic matrices multiply under composition.

For a positive 2-by-2 stochastic matrix, the maximum row gap after a common positive column tilt is the difference of the square roots of the diagonal and off-diagonal products, divided by their sum (take the absolute value if needed). For P^l, write t=λ^l. The square roots of the products are A=√(t+(κ²/4)(1−t)²) and B=(κ/2)(1−t). Since A²−B²=t, the coefficient is t/(A+B)², giving the displayed formula. For l=1 this is the usual single-edge tilted coefficient θ₁. With p=q, κ=1, θ_l=λ^l and the bound is independent of the marks.

## Actual read cost

For p≠q, the function f(x)=asinh(κ sinh(x)) has
```
f″(x)=κ(1−κ²)sinh(x)/(1+κ²sinh²(x))^(3/2)>0  (x>0).
```
Thus log θ_l is strictly concave in l. For fixed j_b and b, the upper bound is largest when the prefix stretches are as equal as possible, with all lengths differing by at most one. Moreover θ_l/λ^l strictly increases with l (f′(x)<1). If just n and b≥1 are fixed, the largest relaxed upper bound uses a suffix of length **one** and prefix lengths as equal as possible. This optimizes the bound over possible mark patterns, not over jointly attainable tilts.

A convenient consequence valid for each history with b≥1 is
```
Δ ≤ λ exp(−2b f((n−1)L/b)).
```
If b≤α(n−1) for fixed 0<α<1, then Δ ≤ λ θ_α^(n−1) with
```
θ_α = exp(−2α f(L/α)) < θ₁.
```
The inequality is strict for an asymmetric channel because f is strictly convex and f(0)=0. The b=0 bound also satisfies this screen. For p=1/2,q=1/4, θ₁≈0.267949 and θ_(α=1/2)≈0.263243. A weaker closed bound, useful at low mark counts, is Δ≤λ^n (4π₀π₁)^(−b), since θ_l/λ^l≤(4π₀π₁)^−1.

A branch away at one depth and a branch away at another occupy disjoint sets of leaves. Every mark therefore consumes a **different** earlier physical read. Uniformly attaining Δ=θ₁^(n−o(n)) asymptotically, in the sense of attaining log Δ=n log θ₁+o(n), requires marked forks at n−o(n) distinct nonroot levels along that read's path, not just n−o(n) observed leaves somewhere in the tree. If a policy has at most α(n−1) marked forks on every newly queried path, the usual Bernoulli information bound now gives I(root; transcript) ≤ m λ² θ_α^(2n−2)/(4ε(1−ε)), where ε=min(p,q,1−p,1−q). This holds with an expected read budget by summing conditional increments up to stopping and padding afterwards. No sparsity of adaptively generated histories was assumed beyond the stated mark cap. A policy may still use densely marked paths; this proof gives no unrestricted improvement for those policies.

A complete replay at p=1/2,q=1/4 and depth three checked all 8·3⁷=17,496 choices of next leaf and every absent/zero/one pattern on the other leaves by summing conditional likelihoods. The block inequality held on every history, with equality possible for an unmarked path. This is a different mechanism from [exact-row disjoint-support checking](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md): both count support in the named geometry, but the tree multiplies contractions while the Gilbreath checker must rule out individual rival tapes.
