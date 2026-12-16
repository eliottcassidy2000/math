# The first-crossing Collatz bound reaches its critical log exponent

The concurrent [two-ended moving-wall estimate](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md) is stronger. The note below records what the one-sided fixed-wall proof alone yields.

In the [all-prefix occupancy proof](https://github.com/eliottcassidy2000/math/blob/d9af825dfd457d668f53d02dcf04385a857ee253/research/collatz-all-prefix-entropy-occupancy-log-gain.md), put α=log₃2, θ=H₂(α), λ=log(α/(1−α))/log 3 and r*=3/2−λ/θ. For any b>1/θ, uniformly in the translated interval I of length X and the forward-closed injective signed orbit set S, one has
```
|S∩I| ≪_b X^θ (log log X)^(1+bλ) / (log X)^r*
```
for X≥16. Thus the power of log reaches the previous open endpoint with a cost only in log log. This is not a proof that any orbit escapes or that all orbits descend.

Use the same signed affine, first-crossing, and three-block ballot estimates as the linked proof, but charge a word at its first prefix with log multiplier
```
W_t ≤ −D − θ^(-1) log(t+1) − b log log(t+3).
```
The new weighted sum of destination scales is summable:
```
Σ_(t≥1) (t+1)^(-1) (log(t+3))^(-bθ) < ∞.
```
To see that the induction still closes, use φ(X)=X^θ (log log X)^(1+bλ)/(log X)^r* as the comparison function. Group prefix destinations by exact odd count as before. Those with scale below X^ρ (any fixed log₂(3/2)<ρ<1) cost at most O(log² X) times the induction bound at O(X^ρ), which is o(φ(X)). At the larger scales both logarithms are comparable to the original ones. The ratios of capacities are bounded by a constant times the displayed summable series times e^(−Dθ); choose D large so the charged cohorts consume less than half the induction budget.

For each uncharged length-k word, k=floor(log₂ X), the walk stays above −A where A=D+θ^(-1)log(k+1)+b log log(k+3). The same ballot bound times the entropy tilt gives O(2^(θk) e^(λA)(A+1) k^(−3/2)) uncharged words. Now e^(λA) contributes k^(λ/θ)(log k)^(bλ) and A+1=O(log k), giving the asserted φ. Each word has at most a universal constant number of input representatives in I.

Together with summable drift, on either nonrepeating rail the multiplier exceeds
```
j^(1/θ) (log j)^(r*/θ) / (log log j)^q
```
at density-one times for every q>(1+λ/θ)/θ. Choose b>1/θ sufficiently close that 1+bλ<qθ; the bound on exceptions through J is then o(J). It strengthens the strict log-exponent threshold without asserting a pointwise lower bound.
