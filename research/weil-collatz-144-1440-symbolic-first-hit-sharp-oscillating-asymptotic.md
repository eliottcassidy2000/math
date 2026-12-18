# The symbolic 144/1440 first-hit wall has an oscillating ballot prefactor

The [exact finite first-hit calculation](https://github.com/eliottcassidy2000/math/blob/1110f3a1a878eda456fd695b47cc00154b327e49/research/littlewood-collatz-144-1440-exact-first-hit-wall.md) identifies the numerical orbit with the linear slope wall through step 1440. Continue the **symbolic** wall to arbitrary depth. Its survival probability among uniform parity words is
```
n^(-3/2) exp(−n D(β || 1/2)) · (C(η_n)+o(1)),
β = log_3 2,
η_n = ceil(β(n+16)) − β(n+16).
```
The explicit phase factor C is bounded above and below away from zero, but is **not constant**. Thus one constant multiplying the exponential and ballot terms is not enough. This asymptotic does not extend the numerical first-hit identification beyond the verified horizon.

## Translation to a critical tilted walk

Write k_j for the number of ones in the first j positions. Because 531441/196608=3^11/2^16, surviving the symbolic wall means
```
Z_j = x₀+k_j−βj ≥ 0   for all j≤n,
x₀=11−16β>0.
```
At depth n the allowed endpoint lattice above zero is η_n+Z_{\ge0}. The Bernoulli(1/2) word law is uniform on the residue words in the original odd-slope parameter s. Under Bernoulli(β) the increment is centered, with variance σ²=β(1−β). Put λ=log(β/(1−β))>0. Relative to the centered law each word with endpoint y has weight
```
exp(−n D(β || 1/2)) exp(λx₀) exp(−λ y).
```
Here D is the Bernoulli relative entropy β log(2β)+(1−β)log(2(1−β)). The additional 1/8 for the earlier t=8s restriction multiplies the whole expression if counting in that larger address system.

Apply the lattice killed-walk local limit theorem [Caravenna–Chaumont, Proposition 4.1, equation (4.5)](https://fcaraven.github.io/download/papers/carcha2-final.pdf#page=10). The step law is on the shifted maximal lattice −β+Z of span one, with finite positive variance. It cannot return exactly to zero at a positive time from zero, since β is irrational, so the return-to-zero factor in their formula is 1. From the fixed start x₀, uniformly for allowed y≤K log n, the probability of survival and ending at y under the centered law is
```
V⁻(x₀) V⁺(y) / (σ sqrt(2π) n^(3/2)) · (1+o(1)),
```
where V⁻ and V⁺ are the descending and ascending ladder-height renewal functions in that proposition, including the initial height zero. For y>K log n the tilted total contribution, after removing exp(−nD+λx₀), is at most n^(−λK), so choose K>3/(2λ). This proves the asserted asymptotic with
```
C(η)=exp(λx₀) V⁻(x₀)/(σ sqrt(2π))
      · sum_{j≥0} exp(−λ(η+j)) V⁺(η+j),    0<η<1.
```

## Why the prefactor genuinely oscillates

The renewal functions are positive; V⁺(y)=O(1+y), for instance because the nonzero ascending ladder-height increment has a positive probability of exceeding some fixed ε>0. The sum therefore converges uniformly in η and is bounded above and below by positive constants. The first ascending ladder height has an atom at 1−β from a positive first step. Thus at η=1−β the j=0 term has a positive jump in its V⁺ factor. Before multiplication by exp(−λη), all terms are nondecreasing in η, so the other terms cannot cancel that jump. Consequently C has different one-sided limits there. The phases η_n visit arbitrarily close on both sides infinitely often by the irrational rotation, giving different subsequential leading constants.

The [same-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) distinguishes the symbolic slope from integer carry; the [actual shared-height cutoff](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md) makes the centered tilted walk land on a translated lattice; and the [marked-slot rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md) requires retaining the final lattice phase when adding the endpoint masses. Neither a faster symbolic density decay nor its phase oscillation settles positive Collatz descent. The open dynamical step is still numerical agreement outside the checked horizon or an independent control of the omitted offsets.
