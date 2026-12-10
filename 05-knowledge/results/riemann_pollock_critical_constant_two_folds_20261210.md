# The critical Pollock constant has two distinct folding transitions

For the [critical-window marked height count](https://github.com/eliottcassidy2000/math/commit/2736bd162b10f0048448ef9df0daaa96c3fb3fcf), remove the fixed arithmetic multiplier and write its dependence on the rescaled cutoff λ as

    I(λ)=∫_R min(λ,(2/|q(u)|)^(2/5)) du,
    q(u)=−5u³+(25/2)u²−10u+8/3.

There are exactly two positive points where I is not twice differentiable: λ₁=12^(2/5) and λ₂=27^(2/5). At λ₁ a gap opens in the limiting parameter window; at λ₂ a separate admissible interval disappears. The leading singular term in I at each is proportional to a one-sided power 3/2, with opposite occupied sides. This is a different use of the same fold mechanism as in the [cosine-gate edge](https://github.com/eliottcassidy2000/math/commit/3d5798e0d53b2ae682023803a141d0be8e147f6a).

## Local formulas

Put A(λ)=2λ^(−5/2). Differentiating under the integral, valid locally in λ since all parameter boundaries are finite and have measure zero, gives

    I'(λ)=meas{u: |q(u)|<A(λ)}.

The polynomial has one real zero r>1. Its local minimum at 2/3 has value a₂=2/27 and second derivative 5; its local maximum at 1 has value a₁=1/6 and second derivative −5. Everywhere except the two corresponding thresholds the endpoint roots are simple, so the length in I' is analytic. For small λ there is one connected interval; for λ₁<λ<λ₂ there are two; for λ>λ₂ only the interval containing r survives.

Near λ₁, when A drops below a₁, a gap at u=1 has length 2√(2(a₁−A)/5)+O((a₁−A)^(3/2)). Near λ₂, while A exceeds a₂, the interval around u=2/3 has length 2√(2(A−a₂)/5)+O((A−a₂)^(3/2)). These are the two inverse branches of a nondegenerate quadratic critical point; the even terms in the inverse square-root coordinate cancel when subtracting their endpoints. Since A'(λ_j)=−5a_j/(2λ_j), integration gives, with analytic functions B_j on neighborhoods of their thresholds,

    I(λ)=B₁(λ)−(4/3)√(a₁/λ₁)(λ−λ₁)_+^(3/2)+O(|λ−λ₁|^(5/2)),
    I(λ)=B₂(λ)−(4/3)√(a₂/λ₂)(λ₂−λ)_+^(3/2)+O(|λ−λ₂|^(5/2)).

Thus the first singularity is on the larger-cutoff side and the second on the smaller-cutoff side. Neither affects the fixed arithmetic multiplier or the residue-layer shares in the original height count.

## Both ends of the cutoff profile

As λ↓0 the connected window consists of the two outer roots of q(u)=±A. In the centered variable w=u−5/6, the cubic is −5w³+5w/12+13/108. Put R=(A/5)^(1/3). Expanding the endpoint roots gives w_±=±R±1/(36R)+13/(1620R²)+O(R^(−3)), hence the width is 2R+1/(18R)+O(R^(−3)). On integration this strengthens the previous small-cutoff consistency check to

    I(λ)=12(2/5)^(1/3) λ^(1/6)
         +(1/33)(5/2)^(1/3) λ^(11/6)+O(λ^(7/2)).

As λ→∞ the profile saturates at the finite integral I_∞=∫(2/|q|)^(2/5): at the unique simple zero the integrable exponent is 2/5, and at infinity the decay exponent is 6/5. The length of the surviving window is 2A/|q'(r)|+O(A³) by analytic inversion at r and cancellation of even powers. Integrating I' from λ to infinity gives

    I_∞−I(λ)=8 λ^(−3/2)/(3|q'(r)|)+O(λ^(−13/2)).

This last limit is for the already-scaled fixed-cutoff coefficient. It does not justify taking a cutoff λ growing with X in the underlying arithmetic count.
