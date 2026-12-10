# The biased Collatz residue chain has a two-sided linear depth scale

2026-12-10. **Proved for the random residue chain.** Complements the [Fourier clock](collatz_residue_clock_exact_jordan_and_wieferich_plateau_20261210.md) and [Parmenides's depth-uniform coupling bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796884228254329). This does not concern deterministic Collatz descent.

Modulo 3^a choose x↦x/2 with probability α∈(0,1) and x↦(3x+1)/2 with probability 1−α. The chain has stationary law π_a supported on the units. Let
    C_+(α) = (1−α)(1+α²)/(1−α⁶),
    C_−(α) = (1−α)α(α²+α⁴)/(1−α⁶).
Then for every unit x and a≥1,
    [α/(1+α)] C_−(α)^(a−1) ≤ π_a(x) ≤ [1/(1+α)] C_+(α)^(a−1).
In particular all allowed residues have positive mass, but the largest mass decays exponentially with depth. Multiples of 3 have mass zero: the even branch preserves divisibility and the second branch always lands at a unit, so stationarity makes their mass equal to α times itself.

## Renewal at the last contracting branch

The stationarity equation at a unit x is
    π_a(x)=απ_a(2x)+(1−α)·1_(x≡2 mod 3)·π_(a−1)((2x−1)/3).
The term at level a−1 sums all preimages of the contracting branch, whose projected law is stationary at that level. Iterating the first term gives
    π_a(x)=(1−α)Σ_(j≥0, 2^j x≡2 mod 3) α^j π_(a−1)((2^(j+1)x−1)/3).
For a≥2, the eligible exponents j have parity ε determined by x, and can be written ε+2h. As h runs modulo 3 the values 2^(j+1)x run over the three residues modulo 9 congruent to 1 modulo 3, because multiplication by 4 cycles those residues. Precisely one h-class makes (2^(j+1)x−1)/3 divisible by 3, and hence contributes zero. All the other terms in the sum are at units. The total remaining geometric weight, including 1−α, lies between C_− and C_+: the maximum keeps h≡0,1 and takes ε=0; the minimum keeps h≡1,2 and takes ε=1. At a=1 the masses of 1 and 2 are α/(1+α) and 1/(1+α). Induction proves the bounds.

## A complementary mixing lower bound

Write h(α)=−α log α−(1−α)log(1−α) for the binary entropy. If k/a converges to any constant c satisfying
    c < −log C_+(α)/h(α),
then the total variation distance from π_a tends to **one** from every deterministic starting residue, uniformly in the start. Indeed for any η>0, with probability 1−o(1) the k branch choices belong to a typical set of size at most exp(k(h(α)+η)), by the law of large numbers for their log probabilities. Their endpoints from a fixed start lie in a set of at most that size, while the stationary mass of that set is bounded by its size times max π_a. Choosing η small makes this latter bound tend to zero. Bounded k is handled directly by 2^k endpoints.

On the other hand the same-branch coupling makes the worst-start distance tend to **zero** when k/a tends to a constant larger than 1/(1−α). The two results bound the depth-scale mixing window without identifying its exact location. For fair branches C_+=40/63, so the lower constant is log₂(63/40), while the coupling upper constant is 2. The exponentially clocked decay for each fixed modulus is compatible with both depth-dependent bounds.
