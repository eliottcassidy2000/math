# The three-tone local leakage curve: the contacts must move

The exact local leakage problem below the [ten-state endpoint](https://github.com/eliottcassidy2000/math/blob/247ee6f32961ca12f7ae68c792ffccfed2ce8079/research/hardy-artin-three-tone-exact-minimum-saddle-certificate.md) has the same three orbit types and a unique ten-state optimizing law. But the numerical edge and repeated-coordinate parameters must both vary: their derivatives with respect to the horizon are near **0.57516** and **0.34895**. This supplies the missing attainment step in the [fixed-contact proposal](https://github.com/eliottcassidy2000/abstract-structures/blob/364c2c843756e79d867c00224a2528d82b5c065f/abstract-concepts/artin-three-tone-endpoint-sharp-leakage-derivative.md#the-whole-exact-local-curve-with-ten-states-both-necessary-and-sufficient). Its fixed-address supporting plane is valid as a lower certificate, but its nearest point need not belong to the two-dimensional contact triangle in the four-dimensional supporting plane. The first-order leakage constant already obtained there is unchanged.

Use the endpoint definitions: F(T,a,b,u,v) is the unnormalized five-moment mixture of A=(0,a,T−a), B=(b,b,T−2b), C=(T/3,T/3,T/3), with masses u,v,1−u−v. For nearby (T,a,b), solve the same four linear equations for d=(d₁,d₂,d₃,d₄,1): equalize the orbit scores and make A and B stationary on the respective boundary curves. The inverse exists by the endpoint certificate. All its strict global separator tests persist in a neighborhood: indefinite interior Hessian, strict concave edge quadratic, strict negative curvature near both maxima of the repeated-coordinate curve, and a compact score gap off these neighborhoods. Hence the only maximum-score addresses remain the permutations of these three orbits. Call their common score h.

For the leakage norm ρ(M)=max(|M₁+iM₂|,|M₃+iM₄|,|M₅|)/3 put

    J(d)=3(d₁/r₁,d₂/r₁,d₃/r₂,d₄/r₂,1),  r₁=√(d₁²+d₂²), r₂=√(d₃²+d₄²).

The exact local solution is specified by the five equations

    F(T,a,b,u,v) + η J(d(T,a,b)) = 0.

At the endpoint η=0 and d is the certified endpoint normal. At fixed T the four parameter derivatives (a,b,u,v) span d⊥, since the original five-by-five endpoint Jacobian is invertible and these four are annihilated by d. The fifth derivative is J(d) transverse to that hyperplane (d·J>0). The implicit function theorem therefore gives unique analytic a,b,u,v,η near the endpoint as functions of T. Endpoint masses are strictly positive, so the solution remains a positive clock. Differentiation against d gives η′=−d·F_T/(d·J)<0. Hence η>0 just below the endpoint. Every exact supporting-plane read gives ρ(M)≥−h/(d·J); the displayed equation attains equality with ρ(F)=η=−h/(d·J). The unsymmetrized named-rank argument from the previous note continues to apply because all three norm blocks saturate and the endpoint ten-by-ten named read matrix remains nonsingular on the moving addresses.

## Why the fixed-address formula is not exact

Let R be the *true inverse* endpoint Jacobian in coordinate order (T,a,b,u,v). Differentiating the five equations and multiplying by R gives

    η′ = −1/(RJ)₁,
    (a′,b′,u′,v′) = ((RJ)₂,…,(RJ)₅)/(RJ)₁.

The integer inverse preconditioner R₀ and the checked Jacobian-loss bound in the endpoint replay give ||I−R₀F′||∞<0.004. The dual-root box there bounds the components of J within 0.001 of (0.98735,−2.83287,−2.18523,−2.05543,3). Direct multiplication with the rational R₀ bounds its first three coordinates on J in (10.18,10.20), (5.85,5.87), (3.54,3.57), and ||R₀J||∞<10.20. Neumann's series puts each true coordinate within 0.004·10.20/0.996<0.041 of its preconditioned value. In particular both contact derivatives are strictly positive, with 0.55<a′<0.60 and 0.33<b′<0.37. Their values near 0.57516 and 0.34895 are illustrative.

For T<T* sufficiently close, the unique optimizer therefore puts positive mass outside the frozen ten addresses. Equality in the frozen supporting-plane bound, which is still a valid bound, would force support entirely on those frozen addresses. That makes that bound strictly suboptimal. The correction is to move the contacts when taking the supporting normal, not just tilt the normal at fixed contacts. This is specific to the three-tone geometry; the analogous tetrahedral supporting plane and contact triangle have the same dimension.
