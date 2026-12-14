# A growing Type II lane bank gives a uniform stretched-exponential sieve

The [fixed aligned lane bank](https://github.com/eliottcassidy2000/each-problem/blob/05d24a98dd6a57f71a52708015efc2775a382fa0/erdos-242/aligned-type-ii-factor-lanes-sieve-and-dickson-blind-core.md) gives arbitrarily large fixed logarithmic savings, and conditionally has infinitely many misses at every fixed bank size. Here the bank grows with the length of the interval being tested, not its endpoint.

**Theorem.** For a sufficiently small absolute ε>0, take an integer T=floor(exp(ε√log H)). In every interval of H consecutive positive integers, all but O(H exp(−c√log H)) have an Erdős–Straus decomposition among the aligned Type II lanes t≤T, for some c>0. One can use only prime divisor probes ℓ∈[T^4,T^8]. For these restricted probes alone the exact number of blind **integers** in each interval is, uniformly in its starting point,

    (1+o(1)) H exp(−μ_T),
    μ_T = γ (log 2) log T + O(1),
    γ = (1/2) ∏_(ℓ odd prime) (1+1/(ℓ(ℓ−1))).

A blind integer here is one that evades the specified prime-divisor tests; it may have a composite divisor hit or a different solution. For prime inputs the conclusion is an upper bound on exceptions, not a count of exceptional primes. This is not a best global bound for #242, and it does not prove the conjecture.

## Distinct residue probes and the mean

For each prime ℓ in the band use all t≤T for which ℓ≡−1 mod 4t. Cover a residue n≡−(4t)^(−1) mod ℓ. For T large the primes exceed 4T, and distinct t give distinct covered residues at the same ℓ. Write ν_ℓ for their number and μ_T=Σ ν_ℓ/ℓ. If n is covered, R=ℓ and S=(4tn+1)/ℓ both equal −1 mod 4t. With a=(R+1)/(4t), b=(S+1)/(4t), the identity n=4tab−a−b gives denominators tab, ntb, nta, even when n is composite.

By partial summation using [Bombieri's large-sieve theorem](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346), for u in the band the total progression prime-count error over moduli 4t≤4T is O_A(u/log^A u) for any fixed A. The moduli are below u^(1/2)/log^B u throughout, since the band starts at T^4. Summed reciprocal-prime errors are therefore o(1). The main term in the band is log 2 times Σ_(t≤T) 1/φ(4t). For the latter use

    1/φ(4t) = (1/(2t)) Σ_(d|t, d odd) μ(d)^2/φ(d).

The harmonic sum after switching d and t gives γ log T+O(1), since the series Σ μ(d)^2/(dφ(d)) and its log-weighted version converge absolutely. This proves the displayed μ_T and records precisely which progression overlap is used. Also Σ (ν_ℓ/ℓ)^2 ≤ T² Σ_(n≥T^4) n^(−2)=O(T^(−2)), hence the independent-residue product P_T=∏(1−ν_ℓ/ℓ)=exp(−μ_T+o(1)).

## A growing truncation, with interval errors retained

For a set of j distinct band primes, their joint hit condition consists of ∏ν_ℓ residue classes modulo their product. Thus in any interval of length H its count is H∏(ν_ℓ/ℓ)+O(∏ν_ℓ) with a uniform constant. Apply the two neighboring Bonferroni truncations at an even and an odd depth near 8e μ_T+2, where e is the base of natural logs. Under the independent model their difference from P_T is bounded by μ_T^r/r! at the corresponding order r. With the chosen depth this is o(P_T).

Over the actual interval, the aggregate rounding error through the larger depth is at most (r+2)(T·T^8)^(r+2), bounding the number of prime tuples crudely and using ν_ℓ≤T. Since r=O(log T), this is H^O(ε²). Choose ε small enough that it is ≤H^(1/2), hence o(H P_T). The two interval counts agree asymptotically with H P_T irrespective of the initial endpoint. In particular the restricted sieve proves the claimed aligned-lane upper bound for all positive integer inputs and therefore for prime inputs. It does not assert that the finite-bank conditional blind families remain blind for these growing banks.

The reusable distinction is between (i) the average number of progression hits from the growing bank and (ii) the explicit rounding budget for intersections in a specific interval. Keeping both makes a growing bank possible without using a sieve theorem whose dimension is assumed fixed.
