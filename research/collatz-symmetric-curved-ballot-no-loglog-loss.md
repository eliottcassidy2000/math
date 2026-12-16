# Symmetric curved checkpoints remove the log-log loss from Collatz occupancy

For either signed shortcut map, any positive forward-invariant set on which the map is injective meets every translated interval of length L in
```
O(L^θ / (log L)^(3/2)),     θ = H₂(log₃ 2) = 0.949955527…
```
uniformly in the set and the interval. This removes the two log-log factors from the [two-sided ballot bound](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md). The new ingredient is to let the first-crossing barrier depend on distance to the nearer endpoint and use a logarithmically curved survival estimate, rather than bounding that curve by a flat barrier of logarithmic height.

## A curved survival lemma with bounded surviving first moment

Let Z_j be a centered random walk with bounded increments and positive variance; we use the two centered Bernoulli step laws, one the negative of the other. Let g(j)=c ln(j+1) with fixed c>0, let x≥0, and kill at the first time τ with Y_j=x+Z_j+g(j)<0. Then
```
P(τ>n) ≪ (1+x)/sqrt(n).
```
Here is an elementary reduction to flat survival (the standard flat bound appears as Lemma 3(iii) in [Addario-Berry and Reed](https://arxiv.org/pdf/0802.2491)). Stop the centered walk at τ∧n and sum the deterministic barrier increments:
```
E[Y_n ; τ>n] ≤ x + O(1) + Σ_(j=1)^n (g(j)−g(j−1)) P(τ≥j).
```
The O(1) is the bounded overshoot, since g only increases. Through time j−1, the curved event implies flat survival above −x−g(j−1). Its probability is at most C(1+x+ln(j+1))/sqrt(j) (enlarge C for j=1). The displayed sum is O(1+x) because Δg(j)=O(1/j). At u=floor(n/2), the rest of the curved boundary moves by only g(n)−g(u)=O(1). Conditional on survival to u, flat survival dominates the remaining event with initial height at most Y_u+O(1). The flat estimate and the bounded surviving first moment give the desired O((1+x)/sqrt(n)). The constants do not depend on x.

## Count prefixes at both ends with the same contractive budget

Let k=floor(log₂ L), α=log₃2, and W_j=o_j−αj for the parity word. Charge a word at its first j≥1 with
```
W_j ≤ −d − C log₃(1+min(j,k−j)),
```
where Cθ>1 and d is a fixed sufficiently large constant. For each time and exact odd count, the affine slope is fixed and the carry through k steps is O(L^γ), γ=log₂(3/2)<1. A cohort has all endpoints in one translated interval of length at most
```
L · 3^(−d) (1+min(j,k−j))^(−C) · 3^(−r) + O(L^γ),
```
where r≥0 is the integer number of odd symbols by which the count lies below the greatest charged count at time j. Injectivity is used only for each fixed j. The recurrence in the linked two-sided proof applies with this symmetric barrier: for φ(L)=L^θ/(log L)^(3/2), shrink factors have an aggregate θ-power bounded by
```
2 · 3^(−dθ) Σ_(m≥0) (1+m)^(−Cθ) Σ_(r≥0) 3^(−rθ).
```
For rigor, cohorts whose linear length is ≤L^η, with γ<η<1, contribute O(k²φ(O(L^η)))=o(φ(L)) times the induction constant. For the other cohorts logs are comparable and the geometric sum above absorbs them after increasing d. No cross-time injectivity is asserted.

## The survivors pay two curved survival costs

Tilt to independent Bernoulli(α), so W is centered. For an uncharged word with endpoint W_k=s>−d, split into three independent blocks of comparable lengths. The first survives the curve from starting height d, with cost O_d(k^−1/2). Reverse and negate the last block's increments; its curve is the same because of min(j,k−j), with starting height d+s and cost O((1+d+s)k^−1/2). Conditional on the outer blocks, the middle sum must hit a prescribed endpoint, costing O(k^−1/2) by the binomial maximum bound. Undo the tilt using weight 2^(θk) exp(−λs), λ=ln(α/(1−α))>0. The sum of (1+d+s)exp(−λs) over the unit-spaced endpoints s>−d is bounded independently of k. Therefore at most O(2^(θk)/k^(3/2)) words survive. Each word has at most two representatives in the starting interval. This closes the recurrence at φ without log-log losses.

For a fixed hypothetical nonrepeating signed orbit with multiplier A_j, at the *critical logarithmic exponent* the count of times j≤N with A_j≤j^(1/θ)(log j)^(3/(2θ)) is O(N), whereas multiplying this threshold by any negative power of log log j makes the exceptions o(N). This is an occupancy restriction, not a proof that escape is impossible. It refines the [fixed-depth first-crossing estimate](https://github.com/eliottcassidy2000/math/blob/4a9a44e0d408f717600698c3ae7d257e2c86b08c/research/collatz-first-crossing-ballot-logarithmic-occupancy.md).
