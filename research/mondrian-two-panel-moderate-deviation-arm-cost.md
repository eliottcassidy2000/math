# Moderate deviations for actual optimizing Mondrian squares

The [joint local law](https://github.com/eliottcassidy2000/math/blob/78008793b2c6f9bac7b0150678869f31a6c3845c/research/mondrian-two-panel-joint-mesoscopic-local-law.md) concerns central windows. The same two-panel grammar has the following tail law. Uniformly sample N from [2^k,2^(k+1)), let d_N be the actual minimum dyadic exponent and choose either arm a_N of any minimizing tree. For **every** sequence b_k→∞ with b_k=o(√k), put
```
Z_k = (d_N−N/5+k/5, a_N−2N/5−k/10)/(b_k√k).
```
Then Z_k has a moderate-deviation principle at speed b_k² with rate
```
I(x,y) = (265/12)x² + 5xy + 5y²
       = (125/6)x² + 5(y+x/2)².
```
In particular, for fixed x>0,
`log Prob[d_N−N/5+k/5 ≥ x b_k√k] = −(125/6)x² b_k² + o(b_k²)`.
Conditionally on that event, the two coordinates converge in probability to (x,−x/2); the outer spine's centered displacement tends to +x on the same scale. Thus even beyond the central limit window, a rarer, more expensive square typically has shorter inner arms, not longer ones. The upper and lower bounds for open and closed sets, respectively, are unchanged if one tests existence of an optimal arm or requires all optimal arms to agree with the event (for the lower bound use an open set, for the upper a closed set).

## Keep the carry exclusion on the same probability scale

The density-one result alone does not transfer a moderate-deviation law: its O(k⁻³) exceptional probability can be much larger than the tail being estimated. Instead set
`h=ceil(sqrt(b_k³√k) + 4 log₂(k+2))`.
Then `h/b_k²→∞` and `h/(b_k√k)→0`. Exclude q=floor(N/5) within Ck of a multiple of 2^h, with C exceeding the fixed near-optimal arm displacement bound, and exclude v₂(N)>h. The excluded probability is O(k·2^(−h)+k·2^(−k)), hence superexponentially small at speed b_k².

On the surviving counts, apply the same exact [signed spine ledger](https://github.com/eliottcassidy2000/math/blob/75d6192239fd0b543388ab148a458c1d7cfbdc74/research/mondrian-two-panel-sharp-two-fifths-logarithmic-dip.md) and [minimizer rigidity argument](https://github.com/eliottcassidy2000/math/blob/5295933b6ebbff2a4c84d679577e8805e3fb324c/research/mondrian-two-panel-minimizer-arm-rigidity.md). Every O(k) perturbation of q changes at most h low digits, and every corresponding perturbation of 2q changes at most h+1. With A=s₂(floor(N/2)) and B=s₂(q), the two formulas become, uniformly over all optimal arms,
```
5d_N = N+2v₂(N)−A−B+O(h),
5a_N = 2N−v₂(N)−2A+3B+O(h).
```
The balancing construction stays within O(k) of 2N/5 as before. The v₂ terms and all errors are O(h), hence negligible compared with b_k√k. This is exponential equivalence, with a proof that controls every optimal arm simultaneously.

## The finite-state tilt

For the centered division-by-five bit rewards, the analytic log Perron eigenvalue is `tᵀΣt/2+O(|t|³)`, with diagonal entries 1/4 and off-diagonal 1/20. Use t=b_kθ/√k. Dividing the log moment generating function by b_k² gives the limit θᵀΣθ/2; the cubic remainder is O(b_k/√k), and the spectral prefactor is bounded and tends to 1. The differentiable quadratic log-mgf theorem gives the counter deviation principle. Equivalently, Chernoff gives the upper bound and exponential tilting at θ=Σ⁻¹z concentrates at z, giving the open-set lower bound. The fixed input and end convention shift A by at most one.

Map the counters by M=[−1 −1; −2 3]/5. Their covariance Γ=MΣMᵀ is the one in the local law. Invert Γ in the quadratic rate; its determinant is 3/1250, giving the displayed coefficients. The unique point minimizing I over the half-plane first coordinate ≥x is (x,−x/2). Away from any fixed neighborhood of that point the minimum is strictly larger, proving the conditional prediction. Since both arms have the same scaled displacement, subtracting their sum from N gives the outer displacement.

The [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a coarse uncertainty bound from the precision required by a later comparison. Here the needed precision is set by a probability scale, not a number of bits: the carry boundary must be exponentially rarer than the event, while its truncation error must still be smaller than the geometric displacement.
