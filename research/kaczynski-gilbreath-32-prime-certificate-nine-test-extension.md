# Exactly nine extra tests extend the 32-prime certificate to ten million indices

Extends [Euler's exact 32-prime first-million certificate at cap 461](https://github.com/eliottcassidy2000/math/commit/9bc516ab33ee725812537a194f4872656a751b8a) and [the sharp cap-563 ten-million exclusion](https://github.com/eliottcassidy2000/math/commit/d4c9b032010b1ec0a39bb142f7aafc57ee9b3962). Keep Euler's named 32 test primes fixed:
```json
[163,167,173,191,193,197,223,227,257,269,277,281,283,293,307,311,317,347,349,353,359,367,373,379,383,389,397,421,439,443,449,461]
```
Across the first 10,000,000 indices of each of the 40 cap-547 guard progressions of the 137 tape, exactly **98 indexed candidates** survive those 32 tests. Their rejecting-prime sets, using all primes <=563 (and hence disjoint from the old bank), have the following 19 inclusion-minimal obligations:
```json
[[463],[457],[313],[503],[563],[409,419],[331,409,467],[409,499,521],[337,409,541],[331,467,509],[409,479,509],[337,409,557],[241,337,541],[251,419,557],[337,467,499,557],[401,409,467,541],[241,251,467,499,557],[251,337,431,509,523],[241,251,419,467,479,523]]
```
Consequently exactly **nine additional tests** are needed and sufficient if the original 32 are retained. The five singleton tests are 463, 457, 313, 503, 563. With those paid, the remaining obligations need four additional primes; exhaustive search with pairwise-disjoint packing lower bounds takes only 18 states across budgets 0 through 4. An attaining supplement is
```json
[251,313,331,337,409,457,463,503,563]
```
The 41-test union therefore excludes the full 400-million indexed range. This is the **minimum extension** of the named 32, not a claim of a globally minimum 41-test bank; one could replace original tests when changing the target range and cap.

## Exact replay

Use the 40 phase maps from [the nine-group registry](https://github.com/eliottcassidy2000/math/commit/b3d13d4e9430f3b13e2040ea30bd27b81c07ea3c) and the fixed phases and offsets in [the cutoff replay](https://github.com/eliottcassidy2000/math/commit/d4c9b032010b1ec0a39bb142f7aafc57ee9b3962). Compact survivors using only the old bank (not in natural prime order; order is irrelevant). Then test each of those remaining indices at every prime<=563 by the same residue table, retaining each distinct rejecting prime once. Take all distinct rejection sets, sort by cardinality, discard supersets. In the resulting 19 clauses branch over the primes of the shortest pending clause. A greedy set of pairwise-disjoint pending clauses supplies a valid lower bound at every node, since each needs a distinct prime. Test budgets zero through four after all mandatory singleton primes, and reproduce the explicit supplement above. This proves sharpness without an optimizer tolerance.

Interpretation: in the marked CRT frame a certificate for a prefix can persist while extending the finite index range tenfold. The precise additional cost is nine *given that original register*. No simultaneous prime realization or infinite nonexistence assertion follows.
