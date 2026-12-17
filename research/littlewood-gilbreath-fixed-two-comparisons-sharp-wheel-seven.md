# The fixed comparison bank (4,8), (5,9) needs the wheel only through seven

For the pinned width-thirteen directed four-gram record, take the comparison bank (g_4<g_8, g_5<g_9), with ties false. The [all-prime two-bit proof](https://github.com/eliottcassidy2000/math/blob/27112dba58a6e9db1963f188851145819308ca96/research/gilbreath-fourgram-sharp-fixed-two-comparison-bits.md) already works with only the primes **3, 5 and 7**, and modulus 7 cannot be omitted *by truncating after 5* for this bank. This is a sharp wheel cutoff for these two named comparisons, not a claim of optimal wheels for other banks.

The replay from the linked proof has two instances of the wheel list `[3,5,7,11,13,17,19,23]`. Replace both by `[3,5,7]` and replace the single census assertion `keep.size!==36` by `keep.size!==38`. Omit the intermediate loop over `keep.values()` between that assertion and `const K=[...keep.values()];`; that loop tests a different three-comparison bank and its additional fiber assertions are not needed here. The untouched terminal check of the fixed two comparisons verifies **zero** counterexamples over the 38 necessary marked templates. Both order directions are covered by orienting the pair toward the later first fail, as in the linked proof. Its upper bound on the non-tail variable and its split between failed prefixes and exact right-edge inversion of live prefixes are unchanged. The replay allows separate starts for the two tapes at each prime.

For sharpness use
```
A = 1 2 4 8   15 16 2 4 8   16 2 4 8
B = 1 2 4 8   16  2 4 8 15  16 2 4 8
```
These both have span 90 and the same four-gram record by a loop swap based at `2,4,8`. Both comparisons read false on both tapes, but their first failures are at depths 4 and 6 respectively. Their doubled cumulative offsets jointly miss 1 modulo 3 and 3 modulo 5. At 7 each tape individually covers every offset residue. This is a wheel obstruction, not an assertion that a consecutive-prime window realizes the pair.
