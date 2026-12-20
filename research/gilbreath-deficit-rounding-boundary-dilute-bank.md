# Exact rounding bias and the finite heterogeneous transition

[Euler's finite rounding law](https://github.com/eliottcassidy2000/math/blob/846da6f539126c0bbcd116d1eb423407c52a1869/research/euler-gilbreath-deficit-finite-rounding.md) restricts the active count to the integers bracketing Qd/z*. The exact choice has a systematic bias: it switches to the **larger** active count just before the halfway point. The argument is uniform in dilute banks as long as the total deficit diverges.

Use [the continuum tangent point](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md) s=z*, put N=Qd/s, and suppose d≤s and N→∞. Every optimum has k equal positive deficits and the remaining deficits exactly zero, with k either floor or ceiling of N. Write N=m+θ, 0≤θ≤1. There is a unique switch θ_m in (0,1), independent of Q, whenever both counts are admissible: choose m below it and m+1 above it. With N_m=m+θ_m,
```
θ_m = 1/2 + C/N_m + O(N_m^(−3)),
C = −1/8 − s Δ'''(s)/(24 Δ''(s)).
```
Numerically C≈−0.302825. In particular the last switch, from Q−1 active lanes to all Q, occurs at
```
d_Q = s [1 − 1/(2Q) + C/Q² + O(Q^(−3))].
```
The optimizer is already homogeneous slightly *below* the continuum transition s. At a switch the two specified count choices tie, with no third type for large N.

## Uniformity in total deficit

Put g(z)=Mz−Δ(z) as in Euler's proof. At the nearest integer count, the common positive deficit differs from s by O(1/N), so the total loss Σg is O(1/N), uniformly in d≤s. All lanes are therefore near one of the two zeros 0 and s. As N→∞ at least one is near s: otherwise, on the small-deficit neighborhood g(z)≥c z, so total loss is ≥c Qd=c s N. The same marginal transfer as in Euler's proof excludes all strictly positive lanes in the near-zero neighborhood, and Jensen makes all active deficits equal. Monotonicity on either side of s then reduces the candidates to floor and ceiling. This argument does not require a fixed positive mean d.

## Switch location

Let h(z)=Δ(z)/z. At k=m the active deficit z=s(m+θ)/m increases from s, so h(z) strictly decreases with θ. At k=m+1 it approaches s from below, so h(z) strictly increases. Endpoints give opposite strict choices, proving a unique switch. Write δ=k−N. Around s, h'(s)=0 and
```
h(s/(1+δ/N))
= h(s)+ (s²h''(s)/2) δ²/N²
  + [−s²h''(s)−s³h'''(s)/6] δ³/N³
  + c₄ δ⁴/N⁴ + O(N^(−5)),
```
uniformly for |δ|≤1. Subtract the values with δ=1−θ and δ=−θ. The quadratic difference carries 1−2θ and the cubic difference is 1/4+O((θ−1/2)²). First this gives θ−1/2=O(1/N). The quartic difference is then O(1/N), so it enters only at order N^(−5), giving the stated O(N^(−3)) remainder for θ. Using h''(s)=Δ''(s)/s and h'''(s)=Δ'''(s)/s−3Δ''(s)/s² yields C. Solving the exact adjacent equality numerically at m=20,100,200 gives N_m(θ_m−1/2)≈−0.302605,−0.302816,−0.302823, respectively.

The [fixed-offset Gaussian staircase](https://github.com/eliottcassidy2000/math/blob/3cdbf315c14d90f77992f9bf14bba521cdb3f5a5/research/gilbreath-omission-rate-all-offsets.md) likewise hides nontrivial finite comparisons inside a leading regime. [The marked beta correction](https://github.com/eliottcassidy2000/math/blob/300475037de282dfc5ef1119961019c1c2795a73/research/gilbreath-full-cube-testing-second-order-offset.md) supplies a separate instance where the next odd term moves a testing boundary. [Square-sum named endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) are an analogous reason to distinguish a mean location from the first admissible discrete comparison. This concerns the Gaussian crossover coefficient, not prime data.
