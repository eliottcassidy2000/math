# The cross-block two-lie square occurs on actual consecutive primes

[Euler's block-parity theorem](https://github.com/eliottcassidy2000/math/blob/a27964502e7b43298b7d197bb2b113196bee1596/research/euler-two-lie-block-parity-trusted-budget.md) identifies the additional witness needed beyond the doubletons: one actual rank/residue fiber must contain 0, the two named pair masks, and their union. Here there is such a fiber at width 16 and lag 32. In fact the exact sieve through 100,000,000 finds one or more such squares in **72 of the 128 fibers**.

Take the eight named blocks {j,j+8}, j=0,…,7, with their even parities supplied, and conditions start rank modulo 16 and start prime modulo 16. Start rank counts the odd prime 3 as index zero. The first closing square in terminal-prime order lies in phase 4, residue 11, for blocks j=1 and j=5:
```
mask         first prime    terminal prime
0              12182347         12183049
514             8989627          8990353
8224             960523           961133
8738            7962859          7963517
```
Each row uses exactly 48 consecutive odd primes. Direct trial division independently checks the four intervals, and their masks are the first 16 mod-4 bits XOR the last 16, separated by lag 32. The segmented-rank convention is the same as in [Hadamard's doubletons](https://github.com/eliottcassidy2000/math/blob/a2ab16dad0daba513f95d52dd93444d9202c0d20/research/gilbreath-sixteen-lane-parity-marks-exact-doubleton-fibers.md): the rank is that of the first prime, not the terminal prime.

Under two wrong raw answers, report ones at physical lanes 1 and 5, zeros elsewhere. All four genuine windows are consistent. On the zero-response path, one trusted XOR would have a nonzero kernel on the two-dimensional span of the pair masks, leaving a genuine nonzero rival. Thus two trusted XORs are necessary in this marked fiber, even with interleaving; Euler's two-check protocol suffices. The all-zero raw response needs only one check on this partition. The union witness is precisely what forces the second check.

## Reproduction

Enumerate odd primes through the cap by an odd-only Eratosthenes sieve. For prime index k≥32 feed the bit [p_k≡3 mod4] XOR [p_(k−32)≡3 mod4] into the top bit of a sixteen-bit mask, shifting right once. At k≥47 record the mask against phase (k−47) mod16 and p_(k−47) mod16, keeping the first terminal prime per cell. Keep only zero, one of eight opposite pairs, or a union of two opposite pairs; this is a bank of 37 masks per fiber. Through the specified cap exactly 2,385 such cells are present. For each fiber look for the four named masks above, allowing any two different pair indices. This is a finite prime read-budget certificate, not a claim of recurrence, a full Euler-tour condition, or an integer cooling bound.

The [coarse endpoint pairing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9f0a109a37c611d8771e8553eea1a82018c51d68/concepts/exact-vs-noisy-traces/gilbreath-prime-coarse-endpoint-pair-query-budget.md) provides another mechanism that gives the same logical blocks; no such coarse endpoint equality is imposed here beyond the supplied parities.
