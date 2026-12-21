# Exact fault overhead for the optimal late folded-wheel XOR banks

Use the [actual distinct-word optimal XOR banks](https://github.com/eliottcassidy2000/math/blob/30dc391cfd597037512c9c86b2ae45e080dcc773/research/gilbreath-folded-wheel-optimal-actual-word-xor-banks.md). A parity of their outputs is again an XOR of the original packed physical planes. Thus any linear error code applied to the bank is a fixed physical XOR bank, with no adaptive queries or claim about obtaining those bit planes from primes.

For one erased answer the exact optimum is k+1 when the clean optimum is k=ceil(log₂ D), D>1. Append total parity (one XOR of the original masks). Fewer answers cannot work since any fixed erased coordinate leaves fewer than k bits. Thus the depths 140,145,150,155,160,165 require exactly **8,7,6,6,4,2** queries.

For one wrong answer, disjoint radius-one balls require D(n+1)≤2^n. Apply shortened binary Hamming codes to the k-bit bank, with fixed independent parity checks. A code of length n with k information bits and minimum distance three exists whenever r=n−k, n≤2^r−1: choose n distinct nonzero r-bit parity-check columns including an identity. At depth 140, D=105, k=7, n=10 fails 105·11>1024, but n=11,r=4 exists. At depth 145, D=58, k=6, n=9 fails 58·10>512, and n=10,r=4 exists. At depth 160, D=6, k=3, n=5 fails 6·6>32, and n=6,r=3 exists. At depth 165, D=2, three repeats suffice and are necessary. At depths 150 and 155 the ball bound gives n≥8, while the generic linear extension gives n=9. The actual 5-bit codebooks already rule out any **systematic 8-bit extension of those particular banks**: their 28 and 20 used codewords both have every nonzero 5-bit difference realized. Therefore any linear extension must protect all 32 words, and 32·9>256. This does not rule out a different 8-read XOR bank directly on the physical planes, or a nonlinear recoding.

Summary (all lower bounds include non-linear nonadaptive binary reads):
```
depth   one erasure   one wrong
140         8             11
145         7             10
150         6              8–9
155         6              8–9
160         4              6
165         2              3
```
For the saturation check at 150 and 155, XOR each pair of enumerated observed codes in the cited note; the set is exactly {0,...,31}. More generally any linear protection of an existing readout must have weight≥3 on all its realized pairwise differences. That is the correct difference set to optimize, not merely the count of old codewords.
