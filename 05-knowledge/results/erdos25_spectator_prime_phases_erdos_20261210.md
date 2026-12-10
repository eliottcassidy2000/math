# Erdős #25: phase mixing on primes unused by the sieve

2026-12-10. **Status: proved** uniform phase comparison for restricted multiples unions, with an application to rational blocks in [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). The general conjecture is open.

Let U be a union of sets of multiples, possibly varying with X, and let S be the primes dividing at least one of its generating moduli. Set L=log log X. There are absolute ε,η>0 such that the following holds for large X. Suppose

    Σ_{p∈S, exp(exp(L/2))≤p≤exp(log X/L²)} 1/p ≤ ε L,
    D ≤ exp(η L) = (log X)^η.

For every unit phase r mod D, with w the Haar probability of U conditional on that phase,

    (D/log X) Σ_{n≤X, n∈U, n≡r mod D} 1/n ≤ (1+O(1/L)) w.

There is **no lower bound on w**. The stronger statement proved below brackets the sum between the unmarked coprime harmonic sums at cutoffs X^(1±O(1/L)), each divided by φ(D), at relative factor 1+O(1/L) and additive normalized error O(w exp(−cL)). The result complements the [relative hard phase bound](erdos25_relative_hard_phase_erdos_20261210.md): it gives up arbitrary prime support but gains both the phase range and uniformity in rarity.

## 1. Mix the phase on spectator valuations

Use the zeta law with s=1+1/log X, conditioned on (n,D)=1. Take as spectator primes those in the displayed interval that lie outside S and do not divide D. The valuations on those primes are independent of the indicator 1_U; their unit factors affect the residue of n but cannot change which divisibility rules fire.

As in the [original prime reservoir proof](erdos25_uniform_harmonic_reservoir_erdos_20261210.md), independently flag each spectator prime with probability 2p^(−s)(1−p^(−s)), so each flagged valuation is a fair 0/1 bit and all other valuations can be exposed. For a nonprincipal character χ, at least one third of the reduced classes satisfy |1−χ|≥1, since the mean square is 2 and the square is at most 4. By Siegel–Walfisz and partial summation (D≤log p throughout the interval for η≤1/2), the sum of 1/p over these separated prime classes before removing S is at least L/7 for X sufficiently large: the interval has reciprocal-prime mass L/2−2 log L+o(L). This remains ≫L after removing S for small ε. The expected number of such flags for each χ is therefore ≫L, and the expected total number m is O(L). Chernoff and a union bound over at most exp(ηL) characters show that, except on a flag event of probability exp(−cL), one has m≤C L and each χ has ≫L separated flags. Fix η sufficiently small for this and the following inversion.

Use *all* the flagged bits. Conditional on good flags and all nonbit data, the absolute phase-character coefficient at each nonprincipal χ is at most exp(−c'L), by the product of (1+χ(p))/2 and the separated bits. Character inversion therefore puts the probability of each unit phase between (1±O(exp(−c''L)))/φ(D). Importantly the bad-flag event is independent of 1_U: both the flag variables and any internal randomness creating them belong to spectator primes only. Thus a bad flag set cannot have a cost larger than exp(−cL) times the uncut zeta probability of U, which is at most w by valuation domination.

## 2. Preserve membership and bracket the hard cutoff

Conditional on good flags and nonbit data, let n⁻ and n⁺ be obtained by setting all flagged bits to 0 and 1 respectively. They give the same value of 1_U, and n⁺/n⁻≤X^(C/L) since m≤CL and log p≤log X/L². Put X₋=X^(1−C/L), X₊=X^(1+C/L), and F_T(n)=1_U(n)n^(s−1)1_{n≤T}.

For every choice of bits, F_X is bounded below by 1_U(n⁻)(n⁻)^(s−1)1_{n⁺≤X} and above by 1_U(n⁺)(n⁺)^(s−1)1_{n⁻≤X}. These envelopes are independent of the bits. The lower envelope is at least exp(−C/L)F_{X₋}(n) and the upper envelope is at most exp(C/L)F_{X₊}(n). Indeed, n≤X₋ implies n⁺≤X, and n⁻≤X implies n≤X₊. Imposing the phase on the bit-independent envelopes costs (1±O(exp(−c''L)))/φ(D).

Dropping bad flags from the lower unmarked sum costs at most e² w exp(−cL) in zeta expectation, and adding their contribution to the upper marked sum costs the same. Undo the zeta normalization, ζ(s)∏_{p|D}(1−p^(−s))=(1+o(1))(φ(D)/D)log X. Taking η sufficiently small absorbs the factor φ(D) in the normalized bad-flag charge. This proves the stated bracket.

For the upper consequence apply the [coefficient-one coprime harmonic inequality](erdos25_relative_hard_phase_erdos_20261210.md) at X₊. It bounds the U sum by w times the full coprime harmonic sum, whose value is (φ(D)/D)log X₊+O((1+log D)²) by Möbius inversion. The error divided by (φ(D)/D)log X is O(1/L), as D≤exp(η L) with small η. Haar conditional membership is invariant across unit phases because it uses only valuations. This proves the estimate including w=0 (the coprime U set is then empty).

## Uses and a ceiling

The [rational-block theorem](erdos25_relative_soft_phase_bound_erdos_20261210.md) can use this comparison for blocks with coprime private generators and reduced phase −a_B/d_B modulo b_B. For example assume b_B≤(log m_B)^η and that the total reciprocal sum of all primes in the private support of each block is at most ε log log m_B. At each Y=(1+θ)b_B X once X≥m_B, the spectator criterion holds. The same block cost O((w_B/d_B) log X) and stopping cut follow, with no rarity condition. This permits private masses as small as those obtained from individual very deep prime powers while retaining all overlaps within a block.

A scale ceiling applies even to U consisting of the multiples of one power of 2. Take X=2^j, odd D, and r=X mod D. The n=X term alone gives normalized marked mass at least D/(X log X), while w=1/X. Thus an unrestricted uniform coefficient-one statement cannot extend to D≫log X, even though all but one prime are spectators.

The structural source is the [March tournament path tiling decomposition](https://github.com/eliottcassidy2000/math/commit/54f9ed0597b40be88a8393452c94eeee89c3fa9c): separate coordinates that affect a constraint from those that can move freely after fixing it. Here the moving coordinates are primes outside the divisibility support and their action preserves the entire membership vector. The recent [defining-prime packet separation](https://github.com/eliottcassidy2000/math/commit/ab838110d495d1fbe73ea2846d79f20d79a5eab6) and [weighted trace for gluing](https://github.com/eliottcassidy2000/math/commit/0e99c96f1d863779447871738de17b20ee3c2394) motivate retaining the phase channel separately. None of those algebraic results is a proof dependency. For arbitrary shifted congruences, a prime outside the moduli can still alter residue membership, so this is not a general #25 argument.
