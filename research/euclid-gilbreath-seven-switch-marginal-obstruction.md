# A Gilbreath trade invisible to every small named marginal

The [seven-switch tournament cut trade](https://github.com/eliottcassidy2000/math/blob/24e1998fff1ba69ca7436a97fb21796c8f7e8d3c/research/euclid-two-hidden-pairs-24-nonunique-seven-switch-trade.md) makes a precise transfer to Rule 90 and absolute prime-gap differences. This uses the cutoff in [atlas C13](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the transfer below is first an all-wheel construction, then a small actual-prime test. Neither part concerns a failure of the leading wall.

Set s=2^(r−1)−1 with r≥2, and take a tape of length 2s+1. Its first 2s entries are pairs independently ordered (A,B) or (B,A); its final entry is fixed at A. Let the switch bit be one if B comes first. Every board has the same unordered adjacent pairs, same full histogram and same cumulative offsets at the pair boundaries. The depth 2s=2^r−2 apex is 0 or B−A according as the XOR of all s switches is 0 or 1. The first absolute difference takes values 0 and B−A and every later difference is XOR in those units, so the apex is the Pascal-row bit sum of the original binary tape. Row 2^r−2 has a 1 exactly at the even positions, hence reads the first entry of each pair and the fixed tail.

Uniform even-switch and odd-switch banks have identical marginals on every choice of at most s−1 named entries (even with the fixed pair totals supplied). One pair remains unread, and flipping it bijects the two conditional fibers. The signed trade has the smallest support possible for that full marginal equality, 2^s, by the slice induction from the cut trade.

**Simultaneous all-wheel admissibility.** Take A=P, B=2P, where P is the product of primes at most 3s+1. Each pair advances by 3P; its two possible interior offsets are one and two units of P. The union of all endpoint offsets is exactly {0,P,…,(3s+1)P}. For any prime dividing P all are in the same residue, and for a larger prime the union has fewer positions than that prime (if the prime equals 3s+2, the union can actually fill all residues). To cover that possible last prime, use the primorial through **3s+2**. This scale admits a *common* starting residue for every finite wheel, shared by all boards. For r=4 this is 128 boards agreeing through all six-site marginals, with opposite depth-14 apices. A common finite wheel phase does not assert that any of those boards occurs on consecutive primes.

**Unconditional actual-prime test at depth six.** In the table, a mask is the little-endian sequence of three switch bits. Trial division of every integer in the listed interval gives exactly the eight required consecutive primes for each row, and direct iteration of the seven gaps verifies the apex.

| A,B,tail | mask | first prime | last prime | apex |
|---|---:|---:|---:|---:|
| 12,18,12 | 2 | 35625979 | 35626081 | 6 |
| 12,18,12 | 3 | 62306969 | 62307071 | 0 |
| 6,24,24 | 3 | 45105367 | 45105481 | 18 |
| 6,24,24 | 4 | 98303867 | 98303981 | 0 |

When the tail is B, the XOR formula has an extra one, accounting for the second pair of examples. An odd-only Eratosthenes sieve through 100 million found eight distinct palette-and-mask combinations for this three-pair test (five palettes), none with all eight masks. This is not a claim that the full matching of all six-site marginals has been attained by actual primes. It shows that the simpler individual certificate from unordered pairs plus cumulative offsets already fails on actual prime blocks, with the same gap values on both sides. The first marker to add is the parity of the marked positions, not a tighter sum bound.
