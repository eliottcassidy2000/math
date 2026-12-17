# Balanced same-shore reuse with uniform prime-carrier density

[The fixed-modulus carrier theorem](https://github.com/eliottcassidy2000/math/blob/ff24abc7c850109e82a8ac534b782f4813c6edf4/research/twin-balanced-visibility-sharp-with-all-primitive-gates.md) supplies a positive limiting fraction of prime carriers for each fixed pair. Dirichlet GRH makes this uniform in the pair, even in polylogarithmically short carrier intervals. This is a conditional count of incidences with nonzero quotient Möbius values, not a signed estimate.

Fix A≥0. Let P be large and P/(log P)^A≤H≤P. Take positive odd squarefree a,b=a+2 and q=ab with

    q ≤ √P/(log P)^(A+8).

Fix the unit carrier class mod 2q by ap≡−2 mod b and bp≡−2 mod a. Let G(P,H;q) count carrier primes p∈(P,P+H] for which both (ap+2)/b and (bp+2)/a are squarefree. Under Dirichlet GRH, uniformly for these parameters,

    G(P,H;q) = [Li(P+H)−Li(P)]/φ(2q) · [ρ(q)+O_A(1/log log P)],

where the exact local product from the fixed-pair theorem is

    ρ(q) = ∏_(ℓ|q)(1−1/ℓ²) · ∏_(odd ℓ∤q)(1−2/[ℓ(ℓ−1)]).

The factors are positive and the product is bounded below by an absolute positive constant.

## Uniformity despite the prime carrier

Put M=c log log P, with a sufficiently small absolute c. Impose both quotient gates at odd primes ℓ≤M by CRT. Their joint modulus is 2qW, where W=∏_(3≤ℓ≤M)ℓ²≤(log P)² by Chebyshev. There are at most W classes above the carrier class. If ℓ|q, exactly one of the ℓ² lifts is excluded; if ℓ∤q, exactly two of the φ(ℓ²) reduced lifts are excluded. The prime count in each reduced lift has the usual [GRH prime-progression error](https://academic.oup.com/qjmath/article/74/4/1505/7240642) O(√P log²P) by partial summation of the uniform von Mangoldt estimate (this intentionally allows an extra log). Thus the joint finite-gate error is at most O(√P log⁴P). Relative to H/[φ(2q) log P] this is O(log^(−3)P) in the stated range.

For M<ℓ≤P^(1/10), including primes dividing q, the failure occupies at most two reduced classes modulo 2qℓ². The [interval Brun–Titchmarsh inequality](https://www.math.columbia.edu/~goldfeld/Brun-Titchmarsh.pdf) applies because log(H/(2qℓ²))≫log P. Its total bound is O(H/[φ(2q)M log P]), since φ(2qℓ²)/φ(2q)≥ℓ(ℓ−1). This avoids imposing a moving cutoff past the prime factors of q.

For larger ℓ, ignore primality. The two quotient values are O(P) uniformly because a and b differ by two. Counting the bad progression classes directly gives O(H/(qP^(1/10))+√P); dividing by the carrier main scale is o(1/log log P). Finally the missing Euler-product factors cost O(1/M). Summing proves the stated asymptotic. This proof keeps the joint small-square test and only estimates the rare large-square failures individually.

## A growing-modulus consequence

Choose any fixed 0<α<1/4, take a among the squarefree pairs (a,a+2) with P^α<a≤2P^α, and choose H=P/log P. There are ≫P^α such pairs by the fixed theorem's elementary squarefree-pair sieve. For each pair the uniform count gives ≫P/(q log²P) surviving prime carriers; summed with their moduli this is ≫P^(1−α)/log²P incidences. For each surviving pair and prime, taking X=(bp+1)/2 as in the original construction puts both starts in one octave, with R=b and the live cutoff Y=p−1. The ratios q/(RT) and R/√q tend to one uniformly as P grows. In start-scale coordinates the genuine-carrier result thereby reaches every fixed exponent below 2/5 for q, still far below the main Chowla frontier. The count says nothing about cancellation and makes no unproved claim that a given pair of large prime gaps occurs around consecutive primes.

Three archive transfers: [residue-tree precision](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggests preserving the gate in the correct prime-power fiber; [local Euler bands](https://github.com/eliottcassidy2000/math/commit/9e3161b650d5271fc040b25d47f19b0a47ca32b3) suggests paying for different bands separately rather than treating the rare tail as a main term; [coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) separates simultaneous small-gate compatibility from a bound on the cost of the exceptions.
