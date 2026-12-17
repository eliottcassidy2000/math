# Exact real-price phase switching under persistent Markov signs

The [fair-sign off-grid formula](https://github.com/eliottcassidy2000/math/blob/b348f1889c915c1db2fa5c1cf70624861fc24086/research/parity-wheel-ideal-phase-switch-exact-real-prices.md) and the [Markov small-price result](https://github.com/eliottcassidy2000/math/blob/c13c7515b374f21723cba796af00bd6ad39719e8/research/weil-gilbreath-weak-penalty-markov-correlation-and-prime-audit.md) combine to give the exact ideal rate at **every** real switch price. Let the sign process be stationary symmetric, retaining its last sign with probability a, with b=1−a and 0<a<1. The weighted reward is Σ_i (λ/2) σ_i X_i minus c per switch. Put m=floor(2c/λ), β=2c/λ−m. Then the ideal long-run reward is

    J_(λ,a)(c) = (1−β) J_m + β J_(m+1),
    J_j = λ a / [2(1+b(j−1))]    (j≥0).

In particular J₀=λ/2. For c bounded away from zero and λ tending to zero this gives λ²a/(4bc)+O_a(λ³) and reproduces the known curvature estimate. The interpolation is exact for the switching model, not for the merged-gap optimizer.

## Stationary flow on the interlaced ladders

Keeping the last input sign, use the clipped score-difference chain on [0,W], W=2c/λ, with a step of ±1 and clipping. For W=m+β with 0<β<1 there are ladders A_j=j and B_j=W−j. They communicate through A_m→B₀ and B_m→A₀. Crossing changes ladders but not the rule assigning the next sign from the previous one. A sufficiently long run of either sign reaches a boundary regardless of initialization, so this finite class suffices.

Assume first m≥1. Write u_j,v_j for the stationary masses at A_j with last signs plus and minus, respectively. Symmetry swaps signs on ladder B. At A₀ only minus arrivals are possible, and at A_m only plus arrivals are possible. Let f be the current from A_m to B₀; thus f=a u_m. For 1≤j<m, balance the net current across the edge from j to j+1:

    u_(j+1)−v_j=f,    u_(j+1)=a u_j+b v_j.

Consequently u_j−v_j=f/a, and successive u_j slope downward by bf/a. Explicitly,

    u_j=f[1+b(m−j)]/a,    v_j=bf(m−j)/a   (1≤j≤m),
    u_0=0,                v_0=u₁/b=f[1+b(m−1)]/(ab).

The boundary balance at A₀ receives the flow from the other ladder, plus the holding and the arrival from A₁; these formulas satisfy it. Normalize the two symmetric ladders to get

    f = a / [2(1+b(m−1))(m+1/b)].

At A₀ an outward proposal has probability a conditional on the only possible last sign, and overshoots by one. At A_m the outward transition has stationary flow f and overshoots by 1−β. Including the symmetric ladder and multiplying by λ/2 gives J=λ[a v₀+(1−β)f]. Substitution yields exactly the interpolation above. When m=0 the two endpoints hold with probability a and exchange with b. The overshoots are one on holding and 1−β on crossing; this again gives the formula. Integer W follows by continuity, since for a given sign word the optimal reward per letter is 1-Lipschitz in c, and that bound persists in the long-run limit.

Thus correlations change both the stationary mass and the ideal gain at each price, even when individual bits stay fair. The fair case a=1/2 reduces to the reciprocal-linear interpolation; actual prime colors need not follow either model.
