# One whole prime-test erasure is possible at row 174; two are impossible

**Finite eight-million-prefix theorem.** Retain the usual half-gap bins, anchor 3, and use all odd prime-divisibility tests through 60,834,196, with the ordinary exception at the test prime itself. Even if any one entire prime test is erased, *every* remaining completion of the 8,388,608 bins ends at 148,948,157, has the same entire row 174, and preserves the leading wall. No endpoint or exact gaps are supplied as extra observations. The ceiling here is a sufficient bound, **not** an optimal bank. In contrast, no prime-only bank can tolerate two whole-test erasures for these bins and this row.

This establishes the existence side of the robust question, separate from the [twenty-test lower bound](https://github.com/eliottcassidy2000/math/blob/0ecf009aed6b7f972f6a0958b1302ee637799a24/research/littlewood-row174-one-erasure-twenty-test-lower.md) on bank size.

## Turning a divisibility fault into a power exception

Each coarsened gap is at most four larger than the true full gap, so all possible numbers on the reconstructed tape are at most B = 148,948,157 + 4(8,388,608) = 182,502,589. If an odd composite up to B has two different prime factors, both are at most floor(B/3). If it is a prime power of exponent at least two, its prime base is at most sqrt(B). Consequently, after erasing q, the permitted numbers are exactly primes and powers of q up to B. This is a union at the level of possible vertices, not a promise of primality.

If q is outside Shannon's [certified eight-test panel](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md), that panel is still present, so the claim follows directly. Thus only eight power families require a replay.

## Exact joined replay (not an adjacent-only hypothesis)

Write P_j for the consecutive-prime fixture starting at P_0=3. This is a reference coordinate for the exact generation and replay of the bins, not data supplied to restrict a completion. At layer j write any candidate as P_j + x. If the gap is exact, x is unchanged; otherwise x is unchanged or changes by the signed 4 determined by which member of the bin P used. Delete candidate values that are neither prime nor a power of q. Starting with x=0, take this finite recurrence through the last layer, including all forward-reachable choices.

The replay found every nonsingleton episode was exactly one layer wide with exactly two states, then returned to x=0; the final layer was a singleton in every case. A closed block with only prime values cannot have an alternate completion: its endpoints enclose exactly as many consecutive prime slots as the block has positions. Thus only blocks containing a power of q can add any complete tape. Tested without assuming an adjacent edit, the recurrence leaves just three one-site alternatives, in different erasure cases:

| Erased test | Power-containing blocks reached | Alternate closed tape |
| --- | ---: | --- |
| 3 | 1 | none |
| 5 | 2 | P[650132] = 9765629 replaced by 9765625 = 5^10 |
| 7 | 2 | P[2453910] = 40353611 replaced by 40353607 = 7^9 |
| 11 | 2 | P[215] = 1327 replaced by 1331 = 11^3 |
| 13, 61, 809, 5897 | 0 each | none |

The replay computes all affected row-174 cells by integer absolute differences on the local cones; all three alternatives agree exactly. None changes the first 174 odd-prime half-gaps; those certify the initial leading wall, and thereafter the common binary row evolves by XOR. The check needs no selection between the surviving tapes. [Executable replay](https://github.com/eliottcassidy2000/math/blob/4ad0d2606ab1d96a8046b528fe0496c0ba9ac088/research/hadamard-gilbreath-row174-one-erasure-prime-power-replay.js).

For two erasures, the [existing row-174 witness](https://github.com/eliottcassidy2000/math/blob/b9b31d19d99b9cf8e80703e70d5262caf96e4ca5/research/hadamard-gilbreath-eight-million-row174-seven-wheel-obstruction.md) replaces just 93,685,643 by 93,685,639 = 5897 × 15887 without changing the half-gap bins or the endpoint. No other prime test detects that tape. Erasing the tests at those two factors leaves a nonbinary row-174 completion, even in an otherwise unlimited prime bank.

The sharp fault tolerance of a sufficiently rich bank is therefore **one**. The smallest such bank and an infinite renewal theorem are separate open targets.
