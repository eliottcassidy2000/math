# The discrete cosine blank transition is a linear density ramp

Extend the [central resonance phase law](https://github.com/eliottcassidy2000/math/blob/972ec3a0f827db97c847ab40f6f25dda209066cb/research/hardy-artin-resonance-grid-no-blank-half-and-phase-law.md) to its full central transition scale. In the exact two-bin shared-offset cosine problem, let s=1/(√2 N), B comparable to N², and Bλ=3+κs+O(s²), for fixed −4≤κ≤4. The natural density of cutoffs at which every integer optimum takes physical blanks is exactly **1/2+κ/8**. Thus the transition in the fraction of budgets is spread across Bλ=3±4/(√2 N), a larger scale than the continuous-frequency correction O(1/B).

With θ={√2 N}, set ζ=θ if θ<1/2 and θ−1 if θ>1/2. Away from the finitely many phase boundaries the integer count satisfies
```
z/(Bs) = max(0,(κ−8ζ)/12)+O(N⁻¹),
```
and on the strict negative branch z=0 exactly. In particular the empirical distribution is the pushforward of a uniform ζ on [−1/2,1/2] by the displayed positive-part function: mass 1/2−κ/8 at zero, and density 3/2 on (0,(κ+4)/12). This concerns the exact scalar read model, not the arithmetic grid proof or the shared-noise problem with continuously chosen frequencies.

## Positive side: read the shifted lattice before rounding quotas

The free relaxed grid optimum uses 0,1 and the better of the two interior brackets, at x=1/2+ζs+O(s²) away from the midpoint. As in the [positive-phase proof](https://github.com/eliottcassidy2000/math/blob/d4cb44e5bd105a16f59a70f0733873b916b5c297/research/hardy-artin-resonance-grid-square-root-blank-burst.md), its free blank probability is π₀=1/4−ζs/2+O(s²). Let c=Bλ. Its physical blank count is B[(1+1/c)π₀−1/c], giving Bs(κ−8ζ)/12+O(1). When κ>8ζ by a fixed margin this is feasible and the same supporting-function identity, uniform contact gap and quota rounding of the cited proof give O(1) count error for every integer optimum. The contact gap still scales as N⁻², since the free supporting function is independent of c. At phase equality no claim is made.

## Negative side: the moving two-bracket switch

Use U=1/2+θs+O(s²), L=1/2+(θ−1)s+O(s²). Retain the virtual blank at 0. If the relaxed signal design uses one bracket x with displacement ξs from 1/2, the necessary dual values are h(x)=−1, h(1)=+1 and
```
h(0)=c[1−F₀(x)/F₀(1)]/[1+F₀(x)/F₀(1)]
    =1−(8ξ−κ)s/3+O(s²).
```
Its curvature tends to 16, and h′(x)=(56ξ−κ)s/3+O(s²). These statements follow by the same interpolation as the central phase proof. Thus if x=U the test against the next lower node L is 56θ−κ<24; the next higher node certainly passes since 56θ−κ>−24. If x=L the test against U is 56(θ−1)−κ>−24, and the next lower node passes since 56(θ−1)−κ<24. Strict convexity gives the same inequality for all farther grid nodes. The strict subcritical condition ensures h(0)<1 by a constant times s at the chosen nearest bracket.

For θ<1/2 the negative branch is κ<8θ. Below t=(24+κ)/56 use the one-upper certificate; above t interpolate h(L)=h(U)=−1, h(1)=1. This two-bracket certificate gives h(0)=1−8(1−2θ)s+O(s²). The required mean of F₀(x)/F₀(1) among the inner reads is (c−h(0))/(c+h(0)), hence its displacement in units of s is κ/8+3(1−2θ)+O(s). It lies strictly between θ−1 and θ when t<θ<1/2 and −4≤κ≤4, so both quotas are positive. For θ>1/2 the negative branch is θ>1+κ/8; for κ≥−4 this implies θ>(32+κ)/56 except at the excluded boundary, so the one-lower certificate always passes.

All these certificates give |h|≤1 on the physical grid and 1−h(0)²≍s on compact strict-phase subsets. In the relaxed design the virtual blank and signal quotas cancel the offset and first regressor, making the Cauchy variance bound tight. Rounding positive quotas changes normalized variance by O(B⁻²), by vanishing first variation and nonsingular information. Taking a physical blank increases the relaxed lower bound by order s/B through the slack at 0, which dominates B⁻². Hence all actual integer optima have zero blanks in these phases. Irrational rotation, with the omitted finite set of boundaries fenced by arbitrarily small arcs, gives the stated density and distribution.
