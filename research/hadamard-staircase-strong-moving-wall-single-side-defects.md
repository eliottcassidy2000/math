# A strong moving wall leaves only single side-count defects

In the signed inverse-location ensemble of 2m probes with weight |t|^α, write X for the count on the positive side, β=(α+2)/2, and D=E[(-1)^(X−m)]. For m/β→0 (β→∞), the full centered side count has
     
    P(X=m+1) ~ m²/(16β²),      P(X=m−1) ~ m²/(16β²),
    P(|X−m|≥2) = O(m⁴/β⁴),
    P(X≠m) ~ Var(X) ~ m²/(8β²).

In particular, the parity read detects almost every actual imbalance in this regime. This is stronger than a parity concentration alone, since a count could concentrate on even nonzero defects in a general model.

## A finite error bound from the paired factors

The [positive-side determinant](https://github.com/eliottcassidy2000/math/blob/e59425553d0fa49143fe6895ff487ca79e1664d6/research/gauss-staircase-far-side-cauchy-product.md) is a Bernoulli-factor count, with complementary parameters paired by reflection. This argument applies to every symmetric |t|^α: multiplication by the reflection sends the compression of the positive half to its complement. Pairing p_i and 1−p_i writes X−m=ΣY_i as a sum of independent symmetric three-point variables, each with probabilities a_i=p_i(1−p_i) at +1 and at −1, and 1−2a_i at zero. Set A=Σa_i. Then Var(X)=2A and D=∏(1−4a_i). For D>0, 4A≤−log D. The probability of two or more nonzero summands is at most 2A² by the second factorial moment. Counting exactly one nonzero summand gives P(X=m±1)=A+O(A²), and indeed
     
    0 ≤ P(X≠m)−(1−D)/2 ≤ (−log D)²/8.

The upper bound is the probability of two nonzero summands; the lower bound holds because every odd defect is nonzero. Also 4A=(−log D)+O(A²) when D tends to one, by expanding each factor (and Σa_i²≤A²). Now use the [moving-wall product](https://github.com/eliottcassidy2000/abstract-structures/blob/e2d8eeb1c5096af3c3f80e8bc051fbe91cc5bde1/abstract-concepts/far-side-parity-moving-wall-crossover.md): in the strong regime, its logarithm is asymptotic to −m²/(4β²), uniformly because each denominator β+i+j is β(1+o(1)). This gives A∼m²/(16β²) and the claimed probabilities. No claim is made about the proportional-growth full law, nor about prime gaps.
