# The Bernoulli control has an eleventh-order threshold for consecutive blind primes

Combine the [eleven-prime fingerprint](README.md) with [Shannon's dilute-wheel law](https://github.com/eliottcassidy2000/math/blob/b4dc6ae0133c3dd6b5a8ddbda88fec53ab6e2957/research/shannon_a203069_dilute_wheel_marked_poisson_law_20261213.md). Keep the ordinary exact prefix of the greedy walk and, for the later wheel-eligible odd stamps in the (3,5,7) wheel, let independent Bernoulli blockers have probability ρ. Count double events in N consecutive odd sites, omitting events whose left endpoint is in the fixed exact prefix or within a fixed isolation margin of a boundary. If ρ=cN^(−1/11) with fixed c≥0, the number of double events converges in distribution to
$$
   \operatorname{Poisson}(c^{11}/105).
$$
For ρ=o(N^(−1/11)), the expected number tends to zero.

**Why one motif.** The finite automaton's forward and backward arguments are for every wheel-compatible continuation, so a double event requires the eleven prescribed occupied stamps. The same eight-step reset is valid on this wheel model by the width certificate. If no other blockers lie inside its fixed isolation margins, this motif produces one double event. As ρ→0, the expected number of motif occurrences with an extra blocker in those margins is O(Nρ^12), which tends to zero at the stated scaling. Fixed boundary regions contribute o(1) away from the fixed seed.

**Why the factor 1/105.** The modulus at the pulse center is p≡47 (mod 210). For the offsets of this motif, mod 3 permits only p≡2, mod 5 permits only p≡2, and mod 7 permits only p≡5. So exactly one of every 105 odd sites can host it, and all eleven sites of each such placement are eligible.

**Why Poisson.** Expand the j-th falling factorial moment of the motif count for each fixed j. For j offsets whose supports are pairwise disjoint the events are independent, with product probability ρ^(11j); there are (N/105)^j+O_j(N^(j−1)) such ordered choices. Join placements with overlapping supports. An ordered list giving t overlap components has O_j(N^t) possible placements since the maximum motif span is fixed. Every component has at least eleven distinct sites; any component with two or more distinct placements has at least twelve distinct sites. Thus all overlapping contributions are O_j(N^tρ^(11t+1))=o(1). The factorial moments are exactly those of the displayed Poisson limit. This is a result for independently randomized blocker bits, not for actual primes.
