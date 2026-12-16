# Read the two CRT shifts from actual prime cutoffs

The [discrete one-prime switch theorem](https://github.com/eliottcassidy2000/math/blob/4b935c9dff907abe7b95547ac06a6ee07fd26872/research/gilbreath-critical-tilt-unique-discrete-wheel-switch.md) supplies an actual prime cutoff X_R at every sufficiently large integer redundancy R, separately for each tilt. The second shift is visible even in the *spacing* of consecutive cutoffs, where the first shift and the Mertens constant cancel.

Write U=R−β and let (θ,β,γ) denote the parameters for R. Then

    U² [ log((log X_{R+1})/(log X_R)) − 1/θ ]  →  γ.

In particular, the ratio of consecutive log cutoffs tends to exp(1/θ), eventually from above on the lower branch and from below on the upper branch, using the [certified signs](https://github.com/eliottcassidy2000/math/blob/051df62c2ab94524fd285ef45f809ecc10f942eb/research/gilbreath-critical-tilt-certified-second-order-shifts.md). Merely differencing the previously known O(U⁻²) location error does NOT establish this limit; one needs the next term, though not its numerical value.

## One extra coefficient (and arbitrary order)

Use the notation f_X, λ, k, w=k/λ and d of the switch theorem. On a fixed compact neighborhood of θ avoiding 1, replace the finite common analytic multiplier by its infinite version with an O(1/X) error in the supremum norm on slightly larger product annuli: log tails of the normalized Euler product are O(Σ_{p>X}p⁻²). Coefficient extraction divided by the common Poisson mass is bounded in this norm by the exact falling/rising-factorial bound. Below the mean the omitted multi-hole intersections are exponentially small in λ, as in the switch theorem.

For a Laurent monomial index a, the normalized one-coordinate multiplier is w^a times a product of factors 1−j/k, j=0,…,a−1 for a≥0, or reciprocal factors 1+j/k, j=1,…,−a for a<0. For |a|≤C log λ, expand the log of this product through order m by expanding log(1±j/k). Every coefficient is a signed finite power sum and is polynomially bounded in |a|. Exponentiation through order m has remainder bounded by O(λ^(-m−1)(1+|a|)^(2m+2)) for fixed m. To see the remainder bound, use Cauchy's estimate in the expansion variable t=1/k on the circle |t|=c/(1+|a|)² with fixed small c: the product and its reciprocal form are bounded uniformly there, and t lies within half that radius for these indices and sufficiently large λ. Multiply the d one-coordinate expansions, sum against the Laurent coefficients, and use their geometric decay to sum the polynomial error. Terms with any |a|>C log λ cost O(λ^(-m−1)) by the exact multiplier bound and Cauchy, taking C large enough. The resulting coefficient functions of w are analytic on a neighborhood of θ by normal convergence. This gives, to any fixed order, an expansion with a differentiable analytic leading function F and F'(θ)>0.

Put t=1/λ, δ=k−θλ, so w=θ+δt. Divide the expansion by t. Its first term is F'(θ)(δ−b), with b=β for k=R and b=β−1 for k=R−1. Solving successive coefficients determines a unique formal boundary δ=b+γt+κt²+…; no new root classification is needed. At the observed cutoff and the immediately preceding cutoff the two signs bracket this formal boundary to the same order. Indeed their λ mesh is O(1/X), negligible at every fixed inverse power by λ=O(log X), and after division by t the truncated boundary equation has derivative F'(θ)+O(t) in δ. Thus for each branch there exists a constant c such that

    λ(X_R)=U/θ − γ/U + c/U² + O(U⁻³).

## Change clock, then difference

By [Mertens' second theorem, with its remainder](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/), λ(X)=log log X+B+O(1/log X), with one common constant B for both branches:

    B = B_Mertens − Σ_{p≤149}1/p + Σ_{p>149}18/[p(p−18)].

The last sum converges, and truncating it costs O(1/X). The new error is smaller than any inverse power of U because log log X_R=U/θ+O(1). Hence

    log log X_R = U/θ−B−γ/U+c/U²+O(U⁻³).
    log log X_{R+1}−log log X_R = 1/θ + γ/U²+O(U⁻³).

This is an observable property of actual successive CRT wheel switches, not a claim about occurrences of either prime-gap pattern.

The mechanism is the same marked-versus-aggregate issue as the [lateral first-hit compiler](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md): retain the discrete one-step receipt before comparing two endpoints. Here the common Mertens offset disappears upon taking the difference, and the extra Laurent coefficient certifies that the error disappears at the necessary scale.
