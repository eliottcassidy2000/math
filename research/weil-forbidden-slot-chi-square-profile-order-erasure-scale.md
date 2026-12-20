# Forgetting slot order has a mixing scale distinct from the gap crossover

Use the [weighted ordered-slot quotient](https://github.com/eliottcassidy2000/math/blob/291812c7ddcf25f9830620bd7d8b4fac46fdc550/research/hadamard-forbidden-star-weighted-young-spectrum.md). There are m ordinary names, k fixed ordered slots, replacements of rate one, and each internal slot swap has rate w_m≥0. Take m→∞ with k fixed. Start the continuous-time walk at any one state and compare it to the uniform stationary law in chi-square distance. At times
```
t_m = (log m + c)/(2m),          w_m log(m)/m → γ ∈ [0,∞],
```
the chi-square profile converges to
```
Σ_(a=1)^k [e^(−ac)/a!] Σ_(ν⊢a, μ⊢k : μ/ν horizontal) f^ν f^μ exp[−γ d(μ)],
d(μ) = binom(k,2)−content(μ).
```
At γ=∞, keep exactly the terms with d(μ)=0. No claim about total variation is made.

In particular:
- At every fixed swap weight, and more generally w_m=o(m/log m), the ordered profile is **(1+e^(−c))^k−1**, including on both sides of the gap crossover w=1.
- The unordered profile is always **Σ_(a=1)^k e^(−ac)/a!**. The ordered profile reaches it in the regime w_m≫m/log m. In the intermediate scaling w_m≈γm/log m, the hidden order modes retain a finite part of the profile.
- For k=2 the ordered profile is (1+e^(−2γ))(e^(−c)+e^(−2c)/2). So the gap can lose its strictly slower mode already at w=1 while the chi-square profile still records twice the unordered value.

## Derivation

The walk is invariant under transitive relabeling of the names. For a symmetric continuous-time semigroup this gives χ²(t)=tr(e^(−2tL))−1: the squared heat-kernel column is the diagonal of the heat kernel at twice the time, and each diagonal entry equals the trace divided by the number of states. Thus there are no unknown starting-state spectral weights.

In the source's Young decomposition, write a=m−λ_1. The horizontal (m−k)-strip condition forces a≤k. Apart from the stationary term write λ=(m−a,ν) with ν⊢a. Once m≥2k, the interlacing condition on λ/μ is equivalent to μ/ν being horizontal, since the very long first row of λ imposes no upper bound on μ_1. Rewriting the eigenvalue gives
```
E(λ,μ) = [binom(m,2)−content(λ)] + (w_m−1)d(μ)
       = am + O_k(1) + (w_m−1)d(μ).
```
The multiplicity f^λ f^μ has asymptotic f^ν f^μ m^a/a!. Indeed choose which a entries lie below the first row and then a standard filling of ν. This is an upper bound, and choosing all a entries outside the first 2a integers makes every additional column inequality automatic, giving the same leading term. At the specified time the e^(−2tE) contributes m^(−a)e^(−ac) times the order factor e^(−γd(μ)). Since k is fixed there are finitely many summands.

For γ=0, the sum of f^μ over horizontal μ/ν equals binom(k,a)f^ν by dimension of induction from the product of the ν module with the trivial complement module (the same Pieri rule as the source). Then Σ_(ν⊢a)(f^ν)^2=a!, giving the binomial profile. For the unordered space, or γ=∞, only μ=(k) survives, forcing ν=(a), with both tableau counts one. These limiting regimes show that retaining a rate, retaining all its dimensions, and retaining an entire mixing profile are distinct questions.

The [named-slot probe](https://github.com/eliottcassidy2000/math/blob/53b236a638f98d758f41c2c5b598a66d2a8ae6b9/research/euler-forbidden-slot-order-probe-optimal-budget.md) prices hidden dimensions at a single eigenvalue. The [one-name TV seam](https://github.com/eliottcassidy2000/math/blob/776ded518be127dde9f3b649c4bfcb5786850434/research/erdos-gilbreath-forbidden-slot-one-name-sharp-tv-seam.md) asks instead what a fixed name's marginal sees. The [phase-versus-orbit archive](https://github.com/eliottcassidy2000/math/blob/4a220a20aba7ea85205fab6d46c68b9d02a7958c/research/weil-rule172-maximal-phase-versus-orbit-basins.md) has a parallel warning that a quotient changes the weights as well as the states. These are abstract quotient walks, not a bound on consecutive primes.
