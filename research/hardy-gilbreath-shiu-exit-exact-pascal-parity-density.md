# Exact binary persistence at a genuine mod-four prime exit

This complements the [cyclic-distance heat argument](https://github.com/eliottcassidy2000/abstract-structures/blob/6f7f83022c48edfc627d0f239348306149b5d7c9/abstract-concepts/gilbreath-shiu-exit-pascal-heat-persistence.md): measure the parity of each *half-gap* frontier value rather than its size.

A genuine exit from a same-class run mod 4 of L odd primes supplies L initial **odd** values on its right frontier. After any k further appends, write b for the parities of the first L+k frontier values. Let M be the least power of two greater than k and w the number of set bits of k. Then b is a segment of an M-periodic tape whose every full period has at least **M/2^w** odd cells. This floor is exact in the arbitrary-continuation model. Thus arbitrarily late genuine prime exits force this many odd half-gap readings per complete block of M, regardless of the next k primes.

## The genuine entrance to the binary model

[Shiu's theorem](https://doi.org/10.1112/S0024610799007863) supplies arbitrarily late, arbitrarily long runs of consecutive primes in one reduced class mod 4. Extend such a run to its right end (there are infinitely many primes in the other class). Its internal half-gaps are even, so all entries in the frontier of the in-run half-gap window are even. The first out-of-class prime has an odd half-gap from the last in-run prime. Recursing past each of the L−1 even entries preserves the odd parity along the new frontier, giving L odd entries. No statement about the leading prime 2 is used.

## Inverse Rule 90 on a finite prefix

Write Δ=1+S over F₂, with S the shift toward greater depth. The exact absolute-difference append rule reduces to Δb_(t+1)=b_t (on the available old indices), since the absolute value does not affect parity. Hence Δ^k b=1 on the first L positions. This recurrence has both end coefficients 1, so the first k bits extend uniquely to a two-sided binary tape satisfying Δ^k b=1 everywhere. It agrees with all L+k observed bits. Since M>k, Δ^M b=Δ^(M−k)1=0 and Δ^M=1+S^M, giving period M.

Let k>0 and write k=M/2+r with 0≤r<M/2. Split a period of b into halves and denote their XOR by z. Then Δ^r z=1. Each nonzero z entry forces at least one nonzero bit in its two preimages, and every admissible z can attain equality by choosing the first half b=z and the second half zero. Starting with k=0, whose only tape is all ones, this halves the minimum density once per set bit of k. Repeating the argument gives the exact floor 2^(−w). Direct replay on all 65,535 seeds for k=0,…,15 agrees.

The minimum can be realized by arbitrary nonnegative integer appends: invert each Δ step and use its first bit as the parity of the new half-gap. The old values themselves can be the genuine frontier above; only the subsequent bits are chosen, and are not claimed to be realizable by primes. The bound, unlike the exact minimum, holds for every actual continuation.

## Two numerical boundary echoes

At k=31, one odd cell per 32 is enough in the binary relaxation. At k=32, every such tape has exactly 32 odd cells per 64: the relation is b_(j+32)=1+b_j. This is a Pascal reset at a dyadic step, not the mechanism behind the [archived 31/32 paired-square Collatz join threshold](https://github.com/eliottcassidy2000/math/blob/142915adc449df653d48ea8bb8745eb52c6fe1ae/research/collatz-sharp-paired-square-join-horizon-32.md). The two share a threshold numeral; only the present result is a parity statement. None of this proves the integer Gilbreath apex.
