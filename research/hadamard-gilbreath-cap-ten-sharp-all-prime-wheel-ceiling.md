# Cap ten: the first four wheel primes allow 55, but all primes allow only 45

Extending [Gauss's half-gap ladder](https://github.com/eliottcassidy2000/math/blob/85a088fbdeca58b20a20596bab98c1e368811f2a/research/gauss-gilbreath-half-gap-ceiling-ladder-seven-eight-nine.md) to half-gap cap 10 reveals why projecting just the first four wheel primes ceases to be sharp. The exact maxima of positive-multiple-of-three third-row runs in the three predecessor residue lanes are **45, 19, 6** in the all-prime-admissible model. At these maxima the minimum original-coordinate spans are **590, 308, 62**. The four-prime wheel alone permits 55 in lane zero; adding 13 alone still permits 51. Neither longer shortest word is all-prime admissible.

This gives an unconditional all-height upper bound for actual consecutive primes under the cap. Attainment of these larger maxima for consecutive primes is only conditional on Dickson as in the earlier wheel work. Actual starts at 3,5,7,11 were checked directly (the first third-row entry is not a positive multiple of three); starts above 11 have unit phase on the four-prime wheel. Starting at 2 violates the positive integral half-gap convention.

## Exact replay

Use the directed four-prime graph with state (u,a,b,c). For each state compute its exact longest continuation by backtracking with memoization; a gray-node revisit signals a cycle (none occurs at cap ten). The longest-continuation number then prunes exact-length enumerations, *without* forgetting any prime-site offsets. At a target length L, there are L+4 selected sites. A prime greater than L+4 cannot be covered, so checking every remaining prime up to L+4 proves full admissibility for that word. The prime 2 is automatic in original coordinates, and the projected wheel (3,5,7,11) is already checked by the state path.

In lane zero, the counts of phase/word pairs at lengths 55,54,…,45 are respectively 4,16,42,74,130,174,272,360,498,616,742. There are no admissible survivors above 45; four phase/word pairs survive at 45, and the shortest words are the following and its reversal:
```
1,6,8,10,2,10,8,6,1,6,8,10,2,7,2,4,2,7,2,4,2,10,5,10,8,10,2,10,5,10,8,10,2,7,2,10,8,6,1,6,8,10,2,10,8,10,2,7
```
The four-phase enumeration counts the actual chosen residues, not just words. At lane one the two length-19 pairs both survive, with minimum span 308. At lane two all 60 length-6 pairs survive, with minimum span 62.

The [standalone exact replay](hadamard-gilbreath-cap-ten-sharp-all-prime-wheel-replay.js) computes these counts and prints the extremal words. This is a bounded-alphabet result, not a resolution of Gilbreath.
