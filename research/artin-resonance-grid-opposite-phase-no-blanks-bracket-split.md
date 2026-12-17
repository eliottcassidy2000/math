# The opposite resonance phase: no blanks, and an interior bracket split

In the [two-bin cosine grid experiment](https://github.com/eliottcassidy2000/math/blob/d4cb44e5bd105a16f59a70f0733873b916b5c297/research/hardy-artin-resonance-grid-square-root-blank-burst.md), let x=(N/j)², B/N² bounded above and below, and Bλ=3+O(B⁻¹). Write θ={√2 N}. The previously measured blank burst was on θ>1/2. For θ in any fixed compact subinterval of (0,1/2), **every sufficiently large integer optimum instead uses zero blanks**. The positive interior allocations have another transition at θ=3/7:
* For θ<3/7, asymptotically all interior reads go to the upper x bracket.
* For 3/7<θ<1/2, the upper bracket receives fraction **4−7θ** of the interior reads, and the lower bracket gets the rest.
* At θ=3/7 the leading fraction is one. This does not assert exact positive-site support or resolve θ near 1/2 on a shrinking interval.

These statements are uniform on compact phase ranges as above, and apply to the exact Stieltjes scalar model, not to the arithmetic Artin estimate.

## First-order localized design

Normalize the information by S=B+1/λ and include the virtual blank as fixed mass 1/(λS)=1/4+O(N⁻²). Use g(x)=(1,F₀,F₁), and the exact continuous certificate h=1−2H/H_max, with H and normalization as in the linked proof. Its dual vector q has T=bᵀq=8+O(N⁻²), and h tends in C² to 1−8x(1−x). A trial with a nearest bracket, the endpoint, no physical blank, and rounded quotas gives S·variance−T²=O(N⁻²) by the exact certificate identity there. The normalized information M of every optimum converges to the same nonsingular three-site limiting information, with masses (1/4,1/2,1/4); this follows from the exact squared residual identity and unique limiting support and weights. For any sufficiently small fixed end neighborhoods, no positive interior read in them is optimal: in the neighborhood of 0 moving to 0 strictly improves it, and near 1 moving to 1 strictly improves it. In fact the sign of the derivative of the variance of a moved observation is the sign of −(gᵀM⁻¹b)(g′ᵀM⁻¹b), uniformly near each endpoint and along the single-read move because it causes only an O(B⁻¹) perturbation to M.

Treat all remaining positive reads other than x=1 as the interior distribution and set y=N(x−1/2) there. Strictly quadratic contact at the interior maximum shows its second moment is bounded, by N²(1−qᵀMq)=O(1). In particular its mean is uniformly integrable. Let the three masses (blank, interior, endpoint) be (1/4,1/2,1/4)+v/N. The residual bound b−TMq=O(N⁻¹) and independence of the three limiting vectors make v bounded. We have v₀≥−O(N⁻¹), since the virtual blank is fixed. Passing to any convergent phase subsequence, put μ=E y for the limiting interior distribution. The linear part of b−TMq, multiplied by N, has coefficients −8 times
```
(v₀+μ/2, −v₁, v₂−μ/2)
```
in the basis (g(0),g(1/2),g(1)); the derivative is g′(1/2)=g(1)−g(0) in the polynomial limit. The Taylor remainder is O(E[(x−1/2)²]+N⁻²)=O(N⁻²). Evaluating its squared norm in the limiting inverse information therefore gives 64 times the sum of the squared coefficients *inside the parentheses* divided by the masses (1/4,1/2,1/4). Minimizing over Σv=0 and v₀≥0 costs (256/3)(μ₊)², with v₀=0 and v₂−μ/2=−μ/6 if μ>0. The certificate-deficit term gives at least 512 E[y²] in N² units: on every bounded y range it converges to this expression and the omitted tail is nonnegative. Thus after optimizing masses the limiting cost divided by 512 is
```
E[y²] + (μ₊)²/6 .
```
The support for bounded y converges to the lattice (θ+Z)/√2. For the minimizing distribution described below, rounding the finitely many physical quotas gives the matching upper bound. In particular every sequence of optima has the asserted limiting distribution and mass deviations, by uniqueness in the limiting problem. This argument does not need a continuum approximation to the lattice y.

## The bracket rule and exact absence of blanks

The consecutive lattice points around zero are y₋=(θ−1)/√2 and y₊=θ/√2. For μ between them the least second moment is the chord of y² through these points, attained only by their mixture. Outside the bracket, Jensen's inequality and monotonicity of y²+(y₊ in the sense max(y,0))²/6 rule out an improvement over the closer endpoint on that side. On the chord the slope of the second moment is (2θ−1)/√2. For θ<1/2 the slope is negative, so the optimum mean is positive and equals min(y₊,3(1−2θ)/√2), as the derivative of the penalty is μ/3 there. The upper-bracket fraction is (μ−y₋)/(y₊−y₋), giving the stated transition and fractions.

Finally, v₀=0 alone would give only o(N) physical blanks. To rule out **even one**, use the first-order residual at each optimum. If μ>0 its coordinates above give
```
g(0)ᵀM⁻¹b = T − 16μ/N + o(N⁻¹),
g(1)ᵀM⁻¹b = T + (16/3)μ/N + o(N⁻¹).
```
The limiting μ is bounded away from zero on each compact phase interval inside (0,1/2). Replacing one physical blank by a read at 1 changes normalized variance by the negative of the difference of these squared responses divided by S, plus O(S⁻²), by expanding the inverse under a rank-two information update. The improvement of order 1/(SN) dominates S⁻², since S is of order N². This contradicts integer optimality whenever even one physical blank is present.

The law illustrates the [gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction between a signed aggregate and its distribution: the constraint prices the *mean* signed error, whereas off-contact reads pay their *second moment*. Keeping only the nearest grid site loses the mixed phase.