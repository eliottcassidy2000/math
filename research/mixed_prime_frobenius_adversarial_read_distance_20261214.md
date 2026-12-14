# Exact adversarial error threshold for mixed-prime Frobenius reads

The [mixed-prime theorem](https://github.com/eliottcassidy2000/math/blob/7a2f81d25aab7eed2e5871dd33e94c6e02ee1543/research/signed_frobenius_mixed_prime_exact_erasure_threshold_20261214.md) gives the first collision for honest reads. The [arithmetic realization and peeling algorithm](https://github.com/eliottcassidy2000/math/blob/62965f5774b27b44ecda7974676118e5f0a4aa57/research/hall_mixed_prime_arithmetic_auxiliary_lifts_and_exact_peeling_20261214.md) make them available as actual factorization data. We now permit adversarially incorrect histograms at whole sheet primes, and possibly known erasures.

Let p₁<⋯<pₜ be the distinct sheet primes, and Hₛ=2^(s−1)·p₁⋯pₛ for 1≤s≤t, with H₀=0. Compare two different base cycle types of degree d≥2. Minimize the Hamming distance between their length-t observation vectors over all pairs of legal lifts. The exact minimum is

    t − max {s∈{0,…,t}: Hₛ≤d}.

In particular with e unknown corruptions and b known erasures, universal exact recovery is possible if and only if

    t>2e+b  and  d < 2^(t−2e−b−1) · p₁⋯p_(t−2e−b).

This is a worst-case conditional transport statement; the signs on uncorrupted reads need not be random, and no assumption of independent noise is used.

## Proof

If a pair matches on s>0 coordinates, it matches on a subset S of s sheet primes. Its base degree is at least 2^(s−1)·prod_(p∈S)p by the zero-line array proof, hence at least Hₛ. Conversely, for any s with Hₛ≤d, use the explicit alternating Boolean cube on the first s primes, padding by common fixed points. This gives coincidence on those s coordinates, while on the remaining coordinates choose arbitrary lifts. For s=0, any distinct cycle types work for the vacuous matches. Together the bounds give the exact distance.

Two honest vectors at distance greater than 2e+b cannot be made identical by erasing b coordinates and changing at most e on each side: any un-erased disagreement costs a change at one side. Conversely, when the distance is at most 2e+b, erase as many disagreement coordinates as needed up to b and split the remaining disagreements between the two sides, at most e each. The remaining readings can be identical. These changes can be made even when a counterfeit histogram is required to be a valid histogram for *some* base type, since it is copied from the opposite honest vector.

There is also a decoder polynomial in d and t for fixed e,b. Enumerate the possible sets of at most e corrupted coordinates among the survivors. On each proposed good set, compute the chain masses and use the CRT and singleton peeling algorithm with its remaining sheet primes. Reject if it fails, yields a negative or nonintegral count, or has the wrong total degree. Check each candidate against the original observations: a candidate and histogram are physically compatible exactly if the numbers of negative-return cycles can be recovered along each prime chain from N_j=p(m_j−b_j)+b_(j/p), with b_(j/p)=0 when the index does not exist, and all b_j are integers in [0,m_j]. This recurrence checks even the last carry into lengths above d. Accept the type with at most e incompatible surviving coordinates. The true type survives; the distance proves uniqueness. Optimizing for e growing with t is separate.

For sheets 2,3,5,7 and one unflagged error, the exact guarantee is d≤11. At degree 12 take the 2-by-3 checkerboard collision; on the two other sheet primes, a forged record can use the first type's read once and the second type's read once. If one needs to protect against failure of some local transport charts, knowing *which* sheet is missing costs one coordinate; an unidentified bad sheet costs two.
