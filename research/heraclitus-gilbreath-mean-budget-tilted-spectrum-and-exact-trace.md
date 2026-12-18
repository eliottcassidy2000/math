# A tight deadline budget kills each strong mode, but not the spectral trace

Combine the [mean-budget continuum prior](https://github.com/eliottcassidy2000/math/blob/e13d965c49298aff5f4371d81fa48a46a67b6d4c/research/heraclitus-gilbreath-deadline-sharp-mesh-and-monge-menu.md) with [Euler's spectral trace](https://github.com/eliottcassidy2000/math/blob/b63e757222f67ceed8e331194ead9d1f576be502/research/gilbreath-deadline-string-exact-spectral-mass.md) and [Riemann's string identity](https://github.com/eliottcassidy2000/math/blob/08217bc50579ba3613840835e4880f658e0e9a11/research/riemann-gilbreath-deadline-string-spectrum.md). Fix L>0. For the prior optimizing I(T;Y)−λ E T with λ≥0, write σ_j² for the nonconstant squared correlations in decreasing order. Then

    Σ_j σ_j² = [(1+λ)/(2+λ)]L
        + [1/(2+λ)^2 − exp(−1−λ)/(2+λ)] [1−exp(−(2+λ)L)].

As the optimal mean tends to zero (λ→∞), this trace tends to L, although the largest squared correlation is asymptotic to 4/λ and therefore vanishes. More generally, when j=j(λ)≥1 and j/λ→s≥0,

    λ σ_j² → 1/[1/4+(πs/L)^2].

This resolves where the nonvanishing trace goes: it spreads across order λ weak modes. The result is about the specified synthetic channel, not actual prime gaps.

## Trace by one tail integral

The output has atom r0=1/Z and density r(t)=C exp(−λt), C=exp(−1−λ)/Z. The input has atom r0−C at zero, density (1+λ)r(t), and atom r(L) at L. For y>0,

    S(y)=∫_[y,L] exp(−2t) μ(dt)
        = C[(1+λ)exp(−(2+λ)y)+exp(−(2+λ)L)]/(2+λ).

The kernel of the conditional-expectation map relative to the product law has squared Hilbert–Schmidt norm S_total/r0 + ∫ exp(2y)S(y)/r(y) dy. Here S_total=r0−C+S(0+). The constant mode contributes one; substituting and integrating gives the stated formula. At λ=0 this is Euler's expression exactly.

## Energy bound and the profile

For g on the output write u(t)=E[g(Y)|T=t], so g=u'+u on (0,L), and the output atom has value u(0). Integrating the cross term with r'=−λr gives precisely

    ||g||_Q²−||u||_μ² = ∫_0^L r(t)|u'(t)|²dt = E(u).

This extends the string identity to the tilted weight without dropping the endpoint atoms. For fixed λ these positive, bounded weights give the same compact Sobolev embedding as the unweighted string, so σ_j²=1/(1+α_j), with α_0=0 and α_j the variational eigenvalues of E relative to the input mass.

Here is a direct exponential-weight estimate (a special case of the general setting of [weighted Hardy inequalities](https://doi.org/10.4064/sm-44-1-31-38)). Put w=u−u(0), X=∫ r w², B=r(L)w(L)². For λ>0, integration by parts gives λX+B=2∫ r w w'≤2√(X E). Thus X≤4E/λ² and

    Var_μ(u) ≤ (1+λ)X+B ≤ X+2√(XE) ≤ 4(1+λ)E/λ².

So every nonconstant squared correlation is at most 4(1+λ)/(λ+2)². For matching asymptotics, restrict the energy to the codimension-two space u(0)=u(L)=0. The substitution u=exp(λt/2)v turns the Dirichlet eigenvalues into

    d_m=(λ²/4+(mπ/L)²)/(1+λ),   m=1,2,...

since its mixed derivative integrates to zero and there are no endpoint masses in this subspace. Min–max gives α_j≤d_(j+1) for j≥0 and α_j≥d_(j−1) for j≥2. The one remaining lower bound α_1≥λ²/[4(1+λ)] is the direct energy estimate above. Squeezing proves the claimed profile, including j fixed, and proves sharpness of the leading 4/λ. It also gives an independent expression for the limiting trace: integrating the profile in s gives L. The exact finite-λ expression uses the tail integral and does not rely on exchanging the sum and limit.

The divergence and capacity criteria separate here. Normalized trace divided by the leading squared correlation, an effective number of modes, grows as Lλ/4 even though the optimized mutual information goes to zero. This is not a change in feasibility rank and not evidence for a prime-height law.
