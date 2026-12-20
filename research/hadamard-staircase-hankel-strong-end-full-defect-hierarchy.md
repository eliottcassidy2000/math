# The strong end of the proportional-wall law has a full defect hierarchy

Within the radius-first limit, then 2m→∞ with β/m→c, let Z_c be the centered side count of the [positive Hankel kernel](https://github.com/eliottcassidy2000/math/blob/de3affca7ea312d14e37b2d0d35220b7252af933/research/gilbreath-moving-wall-positive-kernel-and-log-scale.md). In the subsequent c→∞ limit, for every fixed d≥1,

    P(Z_c=d) ~ P(Z_c=−d) ~ (4c)^(−2d²).

In particular a double defect in the proportional-limit model costs eight powers of c, matching the prediction of the finite-size strong-wall result but without interchanging the limits. The individual Hankel eigenvalues have the sharper law

    κ_j ~ [1/(2·16^(j−1))] c^(−(2j−1)).

## Exterior powers and the constants

Write a=c/2 and r=a+u, 0<u<1. The kernel is the integral of e_r⊗e_r against ρ(r)dr/π with e_r(x)=exp(−rx) and ρ(a+u)=[(2a+u)/(2a+1+u)]^(1/2)w(u), w(u)=sqrt((1−u)/u). For the d-th elementary symmetric sum of the eigenvalues, exterior-power integration gives
    
    E_d = 1/(d!π^d) ∫_[0,1]^d det[1/(2a+u_i+u_j)] ∏ρ(a+u_i) du_i.

The Cauchy determinant is Δ(u)² divided by the product of all d² denominators. For fixed d, their product is c^(d²)(1+O_d(c^−1)) uniformly; the density correction is likewise 1+O_d(c^−1). Under x=2u−1=cos θ one has w(u)|du|=sin²(θ/2)dθ. The polynomials sin((j+1/2)θ)/sin(θ/2) in cos θ have leading coefficient 2^j, hence 4^j as polynomials in u; their squared norm is π/2 by orthogonality of the half-integer sines. Thus the monic norms in u are π/(2·16^j). The squared Vandermonde integral equals d! times their product (expand the two determinants in the monic orthogonal basis). Therefore
    
    E_d ~ c^(−d²) ∏_(j=1)^d [1/(2·16^(j−1))].

To identify the individual eigenvalues despite infinite rank, dilate x by a in the rank-one integral. The vectors become exp(−x) exp(−ux/a), with a prefactor 1/a for the operator. Project onto exp(−x) times polynomials of degree <d. Taylor's pointwise remainder is bounded by exp(−x)(ux/a)^d/d!, so the trace outside that rank-d subspace is O_d(a^(−2d−1)). The eigenvalue tail after d is no larger. Any term in E_d not using the d leading eigenvalues contributes in total at most E_(d−1) Σ_(j>d)κ_j = O_d(c^(−d²−2)). Taking consecutive ratios proves the individual law.

The independent summands for Z_c have mass κ_j²/4 at each sign. For a fixed d, the probability all first d summands are +1 and all others zero is asymptotic to ∏_(j≤d) κ_j²/4=(4c)^(−2d²). The sum of d-fold products involving any later index is lower by O_d(c^−4) relative to that product, by the eigenvalue tail above (or the corresponding estimate on squared eigenvalues). Outcomes with at least d+1 nonzero summands are of still smaller order, by one more elementary symmetric bound. The same argument applies to the negative sign.

This sharpens the rank-one end of the limiting comparison. It is not a uniform statement for β and m growing jointly and does not concern actual primes.
