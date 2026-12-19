# Economical consecutive-prime guards for the depth-23 two-ten survivor

The [depth-24 binary reset](https://github.com/eliottcassidy2000/math/blob/526f41b68f09fa01a4e28b995b00b871318295f3/research/weil-gilbreath-two-gap-tens-binary-reset-depth-24.md) leaves a depth-23 half-gap word and its reversal. Here is the smallest odd-prime guard cap for the pair, compared with the [isolated-ten cap-23 guard](https://github.com/eliottcassidy2000/abstract-structures/blob/695134779f8a8e5193c7c0fd60e10fd2f0fc76ef/abstract-concepts/gilbreath-depth-seventeen-gap-ten-unique-guard-and-prime-sieve.md).

For the forward word `123432151512331332343213`, the raw span is 122 and the marked prime offsets are
```
0 2 6 12 20 26 30 32 42 44 54 56 60 66 72 74 80 86 90 96 104 110 114 116 122
```
There are 37 even holes; odd holes are handled by parity. No guard using primes through 29 can kill offset 14 without hitting a marked position. At prime cap 31 there are 54 complete legal phase vectors that kill all the holes out of 540 legal phase vectors for the odd primes. Among systems using only primes ≤31, the fewest odd primes is **six**, with unique optimum:
```
p       3  5  7  11  13  31
start   2  2  6   4   2  17
```
With parity, this is start = **661247 mod 930930**. The reflected class is **269561 mod 930930**, from n↦−n−122. It is also the least modulus for cap-31 certificates: the six necessary odd primes must include 31, and the five smallest other odd primes are the ones shown. No claim about optimality after allowing primes larger than 31.

## Exact verification

For each odd prime p≤31, take every phase r avoiding the marked offsets and record the set of holes h with p dividing r+h. The sizes of the legal phase banks are 1,1,1,1,1,2,1,3,9,10, respectively. Take their Cartesian product. Of 540 vectors, 54 cover every hole, and no bank before 31 can cover 14 even if multiple phases per prime were allowed. Among the 54 good vectors enumerate the 1024 subsets of odd primes, retaining precisely subsets still covering all holes. Restoring any omitted prime at any legal phase cannot destroy coverage, so this enumerates every candidate smaller guard. The unique six-prime result follows; CRT gives the displayed phases. The residue cover is also an immediate independent verification: none of the 25 marks is zero at any selected phase, every even hole is zero at one, and the required start is odd.

The 25 marked forms after CRT substitution remain admissible: at chosen primes they are all nonzero; at other primes the original pattern was admissible (primes greater than 25 are automatic). Thus Dickson gives actual consecutive realizations if assumed. The guard is not a primality certificate. The [independent finite sieve](https://github.com/eliottcassidy2000/math/blob/1951ae7c58ee913638faa7011d6413bf2e0959ab/research/gilbreath-two-gap-ten-depth-twenty-three-through-quadrillion.md) excludes the two templates through 10^15. The [named admissibility versus realization distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) remains essential; this is not a prime-2 leading-one result.


## Global minimum, without a prime cap

The same modulus 930930 is in fact **globally minimal**, and its phase is unique in each orientation. The argument follows the [uncapped guard method for the shallower word](https://github.com/eliottcassidy2000/math/blob/22a782a2802fed6c52d4ac15c92a9ca09a33170a/research/gauss-depth-seventeen-prime-guard-global-minimum.md), but the covering sets and optimum are separate.

The known modulus bounds the odd product by 465465. A prime larger than the span 122 covers at most one of the even holes. It can be replaced by any unused prime above 122, at the phase killing that same hole and never a mark. No three such primes fit the product budget, since 127·131·137>465465. Any minimizer therefore uses only odd primes through 122 and at most the two primes 127 and 131 above it: otherwise replace a larger prime by a smaller unused one and strictly improve the modulus. Prime powers add no coverage when the task is forcing primality failure by divisibility, so the product can be squarefree.

For each uncovered hole h, precompute allowable primes in that finite set at the uniquely prescribed phase −h mod p. At a search node retain the used primes, odd product, and set of covered holes. Choose an uncovered hole with the fewest remaining allowable prime choices (ties in increasing offset order). Branch on each unused candidate in ascending prime order whose product stays ≤465465, add its fixed phase, and cover every hole at that phase. Stop if some uncovered hole has no remaining candidate. Every inclusion-minimal feasible cover has a branch in this search: whichever hole is chosen, the cover must supply one of its listed unused prime/phase choices. The exact computation visited **7,382** nodes, found no smaller product, and returned just the previously listed phase vector. Reflection carries every feasible guard to a guard of equal modulus, so uniqueness and minimality apply to the reversed word too.
