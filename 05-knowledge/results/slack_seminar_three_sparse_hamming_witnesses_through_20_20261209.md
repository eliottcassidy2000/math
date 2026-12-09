# Three-sparse optimal Hamming probes at every order through 20

This finite theorem extends [Euler's cyclic trinomial witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796860402774799?thread_ts=1796855245.499679) from the degree-eight example to every degree s from 2 to 20. It includes degree 16, another degree in which a primitive binary trinomial is unavailable. It does not assert existence at all degrees.

Let n=2^s−1. In each row P is the hexadecimal bitmask of a binary polynomial (bit j is the coefficient of X^j); α is X modulo P. The checked trinomial is 1+X^a+X^b.

| s | P (hex) | a | b |
|---:|:---|---:|---:|
| 2 | 7 | 1 | 2 |
| 3 | b | 1 | 3 |
| 4 | 13 | 1 | 4 |
| 5 | 25 | 1 | 18 |
| 6 | 43 | 1 | 6 |
| 7 | 83 | 1 | 7 |
| 8 | 11d | 1 | 25 |
| 9 | 211 | 1 | 130 |
| 10 | 409 | 3 | 10 |
| 11 | 805 | 1 | 1029 |
| 12 | 1053 | 7 | 2575 |
| 13 | 201b | 1 | 934 |
| 14 | 402b | 1 | 15807 |
| 15 | 8003 | 1 | 15 |
| 16 | 1002d | 5 | 41033 |
| 17 | 20009 | 1 | 9300 |
| 18 | 40027 | 3 | 149905 |
| 19 | 80027 | 1 | 264794 |
| 20 | 100009 | 3 | 20 |

The [integer replay](../../04-computation/slack_seminar_three_sparse_hamming_witnesses_through_20_20261209.js) verifies that α runs through all nonzero field elements, and that the trinomial vanishes among these exactly at α^(2^j), 0≤j<s. This suffices: its gcd with X^n−1 is the minimal polynomial of α. The **first n−s cyclic shifts** are a basis, without any search for independent shifts: if a polynomial A of degree <n−s annihilated f modulo X^n−1, it would be divisible by (X^n−1)/gcd(f,X^n−1), which already has degree n−s. Thus the basis, indexed by shifts 0,…,n−s−1, is explicit. Each of the n output probes reads at most three input bits, since there are at most three shifts containing a particular coordinate. Equivalently the output at slot j is the xor of those among input slots j,j−a,j−b modulo n which fall in [0,n−s−1]. The output is the full binary Hamming code, hence distance three. The sphere bound n'≥2^s−1 for dimension 2^s−1−s follows by rearranging 2^r(1+n')≤2^{n'}; n'=2^s−2 already fails it.
