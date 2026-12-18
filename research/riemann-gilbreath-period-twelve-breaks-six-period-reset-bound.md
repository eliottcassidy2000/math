# Period twelve beats the exact period-six reset optimum

At depth ten, the [sharp period-six budget](https://github.com/eliottcassidy2000/math/blob/3ca395b417b5944b7947aad4b4aa79aef22541e3/research/riemann-gilbreath-period-six-optimal-phase-reset-budget.md) is 38 prime-phase resets per seam when every sixth return is a passing start. The following period-twelve tape still passes at **every** sixth start, but the two seams have costs **38, 37**, for mean **37.5**:
```
29,39,14,32,75,99,29,3,14,32,87,96
```
Thus imposing the shortest physical period changes the optimum; the [unrestricted gap-six mean budget](https://github.com/eliottcassidy2000/math/blob/24bf3ee1dccd11fd14d801898eaeba783aebf376/research/riemann-gilbreath-forward-reset-friction-and-asymptotic-reversal.md) is now between 35 and 37.5 inclusive. It is not claimed that period twelve is optimal among longer periods, or that 37.5 is best within period twelve.

In this witness, the 37-reset seam drops exactly prime 691 from the 38-reset set. The section below gives the complete list. The asymptotic metric improves too: applying the [periodic Mertens coefficient](https://github.com/eliottcassidy2000/math/blob/c5cc9602fbeee3c88bc795ef6d604477f7756199/research/gilbreath-periodic-hub-phase-reset-mertens-law.md) gives **31.17265501992021… per physical return**, below 31.38266663473679… on the formerly named 38-reset tape. The `10^14`-scaled lower numerator for the new tape is 71821797165896166372 over 23040 unit classes, with 338 distinct maximal gap sizes. The omitted upward rounding per coefficient is less than `10^-14`.

## Raw residue certificate

For each seam s, check both windows [s,s+10) and [s+6,s+16) and compare their union. Use the word array modulo 12 and read each endpoint as `(60060*(j-s)+o) mod p`. At every prime individually eligible at depth ten, both windows omit a residue. The union covers every residue precisely at these primes:
```
0: 257,277,283,293,307,313,317,331,337,347,353,359,367,373,379,389,397,401,409,419,431,439,443,457,461,463,467,499,509,523,541,557,571,587,599,677,691,751
6: 257,277,283,293,307,313,317,331,337,347,353,359,367,373,379,389,397,401,409,419,431,439,443,457,461,463,467,499,509,523,541,557,571,587,599,677,751
```
Prime eligibility can be computed independently by checking whether at least one allowed phase survives 10 returns when each block may choose any of its words. Beyond 2881, there are fewer endpoints than residue classes. The five original wheel primes have a common compiler phase. The coefficient replay is unchanged except for using the displayed twelve words.

The witness was found by allowing short physical edits in a tape of two six-return blocks, then checked directly using raw endpoint occupancy. These are modular phase costs, not bounds on actual consecutive prime runs.
