# The cheapest seven-switch Gilbreath trade uses gaps 54 and 156

Start with [Euclid's seven-switch trade](https://github.com/eliottcassidy2000/math/blob/db8a8fb93ba79b318972996d27b1647d70092a85/research/euclid-gilbreath-seven-switch-marginal-obstruction.md). Seven independently ordered pairs of even gaps (A,B) are followed by the fixed short gap A, with 0<A<B. Write T=A+B. Requiring every one of the 128 words to be wheel-admissible gives **minimum span 1,524**, uniquely at (A,B)=(54,156). Those same words actually have a common wheel phase; this is stronger than separate admissibility. The apex difference is 102.

Every word visits 0,T,…,7T. If any prime q≤8 fails to divide T, these eight offsets already fill its wheel. Hence 210 divides T. Since 3 divides T, a word using both pair orders would fill the 3-wheel unless 3 divides A; evenness gives 6|A. At T=210 there are eight smaller possibilities for A than 54. The following table gives a blocked word and wheel for each; mask 0 means all pairs are (A,B), and mask 1 reverses only the first.

|A|Mask|Blocked wheel|
|--:|--:|--:|
|6|0|11|
|12|0|13|
|18|0|11|
|24|1|11|
|30|0|11|
|36|0|11|
|42|0|13|
|48|0|11|

Replay by listing the 16 endpoints: the eight multiples of T, the seven offsets iT+A or iT+B for 0≤i<7, and 7T+A. For A=54 the union of all words has 23 endpoints. The numbers of starting phases avoiding this union at primes 2,3,5,7,11,13,17,19,23 are respectively (1,2,2,4,1,4,1,5,5). Thus there are 1,600 classes modulo the product of these primes, and no larger prime can be full. T≥420 gives span greater than 1,524, and increasing A at T=210 only increases span.

## Conditional simultaneous occurrence needs no dilation

For an arbitrary finite collection of admissible finite patterns of exact offsets, one can place a disjoint copy of each on one translated line without changing its gaps, conditional on Dickson's conjecture. Let m be the total number of designated offsets. For every prime p≤m each pattern has a phase missing zero; CRT gives a translation for each pattern that realizes its missing phase at all such p. Add independent multiples of the CRT modulus to place the copies in the desired order in disjoint windows. The union then avoids zero mod every p≤m. For each undesignated integer inside the windows assign its own fresh prime larger than the span of the layout and impose a CRT congruence making that integer composite. No such prime can divide a designated offset at its assigned phase, because the two offsets are distinct and closer than that prime. Keep the initial congruences fixed at the small primes as well. After writing the global translation in the resulting CRT progression, the designated linear forms are jointly admissible: primes in the progression modulus were explicitly guarded, and every other prime exceeds m. Dickson gives infinitely many simultaneous realizations at exactly the original gaps. In particular the 128 boards above need no dilution of their difference magnitudes or their shared pair offsets.

This sharpens the conditional switch-word transfer at the marking stage, not at the primality stage. No simultaneous actual-prime realization or Gilbreath leading-wall bound is asserted.
