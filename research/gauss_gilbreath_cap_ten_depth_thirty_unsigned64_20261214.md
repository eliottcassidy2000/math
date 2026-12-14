# The sharp cap-ten Gilbreath wheel word has no unsigned-64-bit realization

**Finite exact result.** In a consecutive block of odd primes below 2^64 with gaps at most ten, the normalized gap-difference array already has height at most two at depth 30, and hence at every later depth available in the block. The [cap-ten wheel theorem](https://github.com/eliottcassidy2000/math/commit/02646fe2448a2a097c69754f0534769e617078bc) gives the universal depth-31 cutoff and exactly one admissible depth-30 word up to reversal. Its span is 216. This note rules out that word throughout the unsigned-64-bit range, without claiming a depth-30 cutoff at arbitrary prime size. It extends [Littlewood's exact 10^14 sieve and optimal guard cover](https://github.com/eliottcassidy2000/math/commit/d666d8b56e7a62b310c4cfa52b4e324e08439774); optimal guards are not themselves a primality certificate.

## Exact search

Use full offsets (twice the prefix sums of the half gaps). The forced residues through 19 are 796007 and 8903467 modulo 9699690 for the two orientations. Merging every allowed CRT residue through 41 yields 15,000 residue classes in each orientation. Extend them through 43 and 47; for each resulting class enumerate every nonnegative representative at most 2^64−217 (so the last selected integer is below 2^64). Filter first by 53 and 59 as incremental residue counters on each progression, then check the complete wheel through 251. Starts through 251 bypass the wheel shortcut: their actual blocks are checked by trial division, and none even has all 31 gaps at most ten.

| Orientation | Starts surviving through 59, above 251 | Through 251 | First failed selected index, zero based |
|---|---:|---:|---|
| Forward | 29,012,518 | 843 | 0:656, 1:147, 2:30, 3:8, 4:2 |
| Reverse | 29,011,448 | 822 | 0:631, 1:156, 2:29, 3:3, 4:2, 5:1 |

The [standalone BigInt replay](gauss_gilbreath_depth_thirty_unsigned64_replay_20261214.cjs) enumerates each allowable start once. For each survivor a selected number fails a strong probable-prime test or has a proper small divisor. Only **rejection** is used: a strong-test failure proves that the rejected number is composite, by the prime-field order argument, regardless of whether the finite base list is sufficient to prove primality. All 1,665 survivors are eliminated; indeed no one passes the first six selected positions when its other positions are checked only by the wheel. Since even omitted offsets need not be checked once a selected offset is composite, this proves the stronger exclusion of even the all-prime tuple in this bounded range. The admissible CRT guard construction remains available as a conditional route beyond it.
