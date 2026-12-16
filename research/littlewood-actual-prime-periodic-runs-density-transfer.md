# Actual consecutive-prime run bounds from period drift and short-interval density

**Setting.** Let P_0,...,P_(mq) be consecutive primes in [X,2X]. The q-gap period repeats m times at the level of signed half-gap differences, not necessarily at the level of gaps. Set g_i=(P_(i+1)−P_i)/2 and suppose g_(i+1)−g_i=s_(i mod q) in {−1,+1} for every available comparison. Write S=sum s_j. The drift across q gaps is S and the physical q-gap spans D_j=P_((j+1)q)−P_(jq) satisfy D_(j+1)−D_j=2qS. The final missing comparison at the end of the run is not used. The density argument below uses **consecutiveness**, not just the primality of the listed terms.

## 1. Positive or negative drift: short-interval density takes a square root

Suppose every length-h subinterval of [X,2X] contains at least c h/log X primes, for some c>0. If q≤c h/(8 log X) and S≠0, then
`m ≪_c 1 + log(X)/|S| + sqrt(h/(q|S|))`.

Proof: reverse the block order if needed for this count and suppose the positive spans increase. When m≥4, the larger floor(m/2) blocks all have span ≥q|S|m, since the first block is positive and their indices are ≥ceil(m/2). Their combined span is ≥ q|S|m²/4. If it is less than h, this gives the square-root term. Otherwise take a length-h interval contained in that stretch. It meets at most h/(q|S|m)+2 blocks with nonempty interior, because all but its first and last blocks lie fully inside. Count at most q primes per half-open block, plus one for an endpoint. Thus it has at most h/(|S|m)+2q+1 primes; comparison with the density lower bound gives m≪_c log X/|S| (the +1 is harmless for large X).

This gives the following for fixed q:
- Unconditional: `mq=O_q(X^(21/80))`, using h comparable to X^0.525 and the lower bound at the end of [Baker–Harman–Pintz, §6, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31). Here 21/80=0.525/2. A fixed sufficiently large constant multiple of X^0.525 makes the lower bound uniform on the dyadic interval. The same result also follows for any uniformly shorter interval density theorem by substituting its h.
- Under RH: `mq=O_q(X^(1/4) sqrt(log X))`, using h comparable to sqrt(X) log X by the [short-interval lower count under RH, Grenié–Molteni–Perelli, §1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/BFCFB1977DDA0C3A7EAE38BCF5A9E4C8/S0025579316000310a.pdf/primes-and-prime-ideals-in-short-intervals.pdf#page=1).

The argument also works without exact periodicity: assume only that adjacent q-gap spans grow by at least 2qσ (or shrink by at least 2qσ) throughout the run. The same bound holds with σ>0 replacing |S|.

## 2. The cap and the wheel constrain different repetitions

If all half-gaps are at most G:
- If S≠0, then `(m−1)|S|≤G−1` by inspecting g_0,g_q,...,g_((m−1)q). If both signs occur and m≥37 with X>37, the [finite wheel certificate](https://github.com/eliottcassidy2000/math/blob/300bc544695db53a228da78785ae19035c79e0fe/research/littlewood-gilbreath-periodic-drift-primorial-obstruction.md) forces `3,710,369,067,405 | S`. For each p≤37, the first p periods realize every period-index residue in every phase of the quadratic formula. Since they contain only primes larger than p, the indefinite local test must pass. In particular, for every mixed nonzero-drift run of period shorter than 3,710,369,067,407, **at most 36 full periods** are possible, without any conditional gap estimate.
- If S=0, each block has the same span D≤2qG. The period boundaries P_0,P_q,...,P_(mq) form an arithmetic progression. Every prime p≤m+1 with p<X divides D, or a term is zero mod p. Since these are consecutive odd primes, the trivial count gives m+1<X for sufficiently large X. Thus `θ(m+1)≤log(2qG)`, where θ is the prime Chebyshev function. The prime number theorem gives `m≤(1+o(1))log(2qG)` as m grows. This argument needs only the prime endpoints and gap upper bound, not consecutiveness.

A Cramér-scale cap G=O(log²X) therefore gives at most `(2+o(1))log log X` full **balanced** periods for fixed q. For the unbalanced mixed case it gives the separate explicit restriction `m≤max(36,1+floor((G−1)/3,710,369,067,405))`. Exact repeated structure is essential. For instance [Shiu's theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) gives arbitrarily long strings of consecutive primes in one unit residue class, so uniform location-independent raw parity or fixed-prime divisibility run bounds would already be false: equal residues mod 4 give even half-gaps, and equal residues mod an odd prime give half-gaps divisible by that prime. Divisibility propagates to interior subrows by absolute differencing. Any such Gilbreath proof input has to retain location, a quantitative cap, or a geometry relative to the prime-2 boundary.

**Open transfer.** For general aperiodic signs we do not have repeated q-gap displacement or uniform block growth; the result supplies neither a Cramér-scale cap nor uniform control of the actual Gilbreath apex. A useful next target is a decomposition into balanced/strongly drifting blocks with a quantitative bound on the total cost of breaks, rather than an appeal to wheel entropy as a pointwise theorem.
