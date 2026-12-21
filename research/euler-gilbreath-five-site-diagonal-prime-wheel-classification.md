# Modulo three selects the exact five-site ambiguity on consecutive primes

Use the [same-unit diagonal boundary](https://github.com/eliottcassidy2000/math/blob/688b36f2ee88690c73c75d046602f6e501330b5f/research/gilbreath-same-scale-shore-rigidity-sharp-diagonal-prime-witnesses.md). Among five sufficiently large consecutive odd primes with unit-scale three-shore representations at different slopes and literal binary depth-three target, there are exactly four pairs of named raw words when the smaller slope is written first:
```
lower  upper  target   first matching prime sites at M>2
00112  21100  00       683 691 701 709 719
00212  21200  11       3491 3499 3511 3517 3527
01022  22010  11       30661 30671 30677 30689 30697
01122  22110  00       691 701 709 719 727
```
In each case the lower slope M is 4 at the first occurrence, and in general it must be 1 mod 3. The cited 3491 example is therefore one of two different nonzero ambiguity shapes; the other appears at 30661. This result restricts prime shapes, not how many times they occur.

## Diagonal and exact wheel

All five primes assumed above 3. The two slopes differ by exactly one by the diagonal theorem. If b is the lower-slope word, the other is b_i+2−i at i=0,...,4. The endpoint symbols of b are 0 and 2. The three inner symbols have, respectively, two, three and two possibilities, giving twelve words before the literal test. Applying absolute second curvature and then one difference leaves exactly the following binary cases:
```
00012 00112 00122 00212 01022 01112 01122 01222.
```
At M=0 mod3 all are blocked because all three old shores occur. At M=2 mod3 all are blocked because the upper slope is zero and all three upper shores occur. At M=1 mod3 the retained residues modulo3 are proportional to i+b_i. For the four words in the table they miss a residue; for each other binary word they exhaust all three. Therefore these four are the only possibilities.

For primes p≥7 five forms cannot exhaust all residues. At p=5, taking slope M=4 already gives a proper subset for every word in the table, and parity is consistent with odd roots. Thus there is no further universal residue obstruction. More importantly, all four have exact adjacency certificates above. To reproduce the first-root claims, sieve through 30697, discard 2 and 3, and scan the five-consecutive-prime windows in increasing order. Infer M from the first gap and the first two marks (M must exceed 2), then test the remaining three affine offsets and the literal absolute differences.

The algebraic product threshold, shared-unit diagonal, and the prime wheel are different restrictions: modulo three removes half of the already literal diagonal words without any probabilistic assumption or test of future primes.
