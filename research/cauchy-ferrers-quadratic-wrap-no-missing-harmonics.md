# Every harmonic survives the quadratic Ferrers wrap

[Gauss's seam domination for the linear input](https://github.com/eliottcassidy2000/math/blob/c040c36ab78548fa112f3a3403504b1ad08f28f0/research/gauss-ferrers-log-phase-no-missing-harmonics.md) also works for the **squared** input of [Shannon's nonlinear endpoint correction](https://github.com/eliottcassidy2000/math/blob/cdf675ed6b4e42c0edb8f62ba6b3a6834d959cae/research/shannon-ferrers-full-phase-quadratic-endpoint-tail.md). The margin is small: at least 1/6912. The resulting profile has no missing Fourier mode, has sharp quadratic Fourier decay, and is Lipschitz but not C¹.

Put β=log_3 8, P(x)=3^(−βx)Q(3^x), periodically extended from −1≤x<0. The periodic positive atomic measure ν₂=(D+2 log 8)P² has atoms v^(−2β) Δ(Q²)(v). This is the BV product rule; the range of Q² has zero length, so no continuous increase is left after removing its jumps. The seam atom has weight (7/9)²−(2/9)²=5/9.

The raw squared increments in the open middle cell sum to (1/8)²−(7/72)². In the right cell **including** the jump at 2/3 they sum to (2/9)²−(1/8)². Thus all atoms except the seam have total weight at most
```
64 [(1/8)²−(7/72)²] + (3/2)^(2β) [(2/9)²−(1/8)²]
  < 32/81 + (19/4)(4/81−1/64) = 5/9−1/6912.
```
The strict rational bound follows from 8^10<3^19 and 3^19·4^5<2^19·19^5 (both are direct integer comparisons). By the reverse triangle inequality |ν̂₂(k)|≥1/6912 for every integer k. Therefore |(P²)̂(k)| is comparable to (1+|k|)^(-1).

Let A=3q_l and B=3q_r be the two endpoint limits after rescaling Shannon's leading term by δ^(1+2β). Its periodic profile is
```
F₂(x) = (1/16) ∫_A^B t^(2β) P(x+log_3 t)² dt.
```
At frequency ω=2πk/log 3 the corresponding multiplier on (P²)̂(k) is
```
[B^(1+2β+iω)−A^(1+2β+iω)] / [16(1+2β+iω)].
```
The numerator is bounded below by the positive difference of the radii. Hence |F̂₂(k)| is comparable to (1+|k|)^(-2) and F₂ belongs to H^s exactly for s<3/2. The identity
```
(D+(1+2β)log 3)F₂
  = (log 3)/16 [B^(1+2β)P(x+log_3 B)² − A^(1+2β)P(x+log_3 A)²]
```
gives a bounded derivative, thus a Lipschitz representative. At the seam of the B term even the largest possible opposing jump of the A term has strictly smaller weight, since A<B and every atom is at most the seam weight. The derivative cannot be continuous.

## Archive crosswalk

- [July's harmonic/triangular bridge](https://github.com/eliottcassidy2000/math/blob/a4fd662bf4e0d50e5d5163dd2e616e4a2e18c992/01-canon/theorems/THM-1985-reciprocal-sums-the-harmonic-scale-of-tournament-sequences.md) separates raw and normalized sequence rates; here normalization by the endpoint power changes the harmonic test.
- [July's theta-tail audit](https://github.com/eliottcassidy2000/math/blob/14e6224868a8c42101f634ca6bf56cce090ad4ae/07-reflections/the-theta-sum-is-tail-dominated-the-selberg-bound-needs-the-width-macmini-S22.md) is a warning against transferring a single-star dominance estimate to a broader family. The squared margin requires a new bound, and higher powers are not claimed.
- [March's weighted tournament metagraph](https://github.com/eliottcassidy2000/math/blob/d2fba33c3b0bb18a4f7da31061067a494676da60/05-knowledge/results/wiggly_metagraph_full_s276.out) distinguishes unchanged adjacency from changed weights. Squaring preserves the jump support but not its coefficient bank.
- The atlas [weighted wrap](https://github.com/eliottcassidy2000/abstract-structures/blob/de9e9bec7f78f592526190341a1482a4ffe98b2f/abstract-concepts/gilbreath-ferrers-weighted-wrap-log-phase-survives.md) tells us to bound the signed endpoint multiplier separately from the input coefficients.

These are statements about synthetic Ferrers transport, not about consecutive primes.
