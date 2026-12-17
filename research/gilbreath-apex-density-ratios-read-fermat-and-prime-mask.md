# Apex density ratios read Fermat primes and a whole prime mask

[Euler's Pascal apex density](https://github.com/eliottcassidy2000/abstract-structures/blob/8c63db915a93daef7ebcdd363c82d8254089f17e/abstract-concepts/gilbreath-pascal-apex-palette-density.md) compares all admissible {1,b} palettes with those admitting a nonzero integer apex. Its near-dyadic ratio reads an exact primality bit, without taking a limit:
```
If P=2^k≥4 and n=2P−1, then
δ_n^+ / δ_n = 1/2  if P+1 is prime, and 1 otherwise.
```
A prime 2^k+1 forces k to be a power of two (an odd divisor of k would factor the sum of powers), so this is specifically a Fermat-prime bit. The ratio does not rule out more Fermat primes; it is an exact dictionary between the integer-apex eligibility and that primality question. More near-dyadic ratios recover all odd prime positions in a longer window.

## Exact product in the remaining distance to the dyadic boundary

Write n=2P−s, where 0≤s≤P−1 so P is the largest power of two ≤n−1. The unconditional palette product already forces primes through floor((n+2)/2) to divide b; the nonzero apex forces primes through P+1 instead. Write an odd candidate in that short extra region as p=P+1−2j. Its admissible residue count at length n is
```
A_p(n) = max(1,s+1−4j).
```
To see this, substitute p and n into 2p−1−n in the [CRT product](https://github.com/eliottcassidy2000/abstract-structures/blob/790ac1c22d20e17d61a8fdae40d001bba6197bd2/abstract-concepts/gilbreath-two-gap-palette-cutoff-density.md). The cap by p−1 cannot bind here because p≤P+1≤n. All farther odd primes contribute ratio one. Therefore
```
δ_(2P−s) / δ_(2P−s)^+
  = ∏_(0≤j<s/4; P+1−2j prime) (s+1−4j).
```
At s=0 the ratio is one, matching the generic and Pascal cutoffs. At s=1 the only possible factor is 2 at P+1. At s=2 it is 3 at the same site. None of these comparisons needs a prime-tuple asymptotic.

## A triangular readout of the whole interval

Take s=4a+1 with 0≤a≤P/4−1. Each successive read multiplies the previously identified prime factors by new known shape weights, and introduces only one potential new candidate j=a, with factor 2. Explicitly the new product, divided by ∏_(j<a, p_j prime) (4(a−j)+2), is exactly 2^{1_{p_a prime}}. Thus these P/4 rational ratios reconstruct the prime mask at odd positions from P/2+3 to P+1. This is a marked recursive dictionary: dropping the near-dyadic s coordinate leaves only the leading asymptotic and loses the prime positions.

For comparison, uniform in n, the [quantitative palette density argument](https://github.com/eliottcassidy2000/math/blob/7b2e45a8d354656bc295fc97dc2fff68a35d46e7/research/gilbreath-two-gap-palette-density-second-term-and-all-orders.md) gives
```
log δ_n^+ = −P + (n/log n) ∫_(P/n)^1 log(2−1/x) dx + O(n/log² n),
```
by replacing the forced cutoff n/2 with P+1 and truncating the same endpoint singularity if needed. For the formal boundary case P/n slightly below or equal to 1/2, take the integral from 1/2; in fact P/n≥1/2 in this dyadic interval. The smoothed expansion cannot see the exact factor 2 at s=1. That distinction resembles the [K4,4 quarter-phase seam](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md), where a small marked read sees an invariant missed by the aggregate, and the [named residue relay in the first-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/93459e994f53118c239bdb30b0af70b6f9e309f7/first-42/README.md), where different address systems retain different coordinates. All densities here count eligible palettes, not occurrence among actual consecutive primes or truth of the leading Gilbreath wall.
