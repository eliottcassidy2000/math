# A genuine final prime successor does not repair a skipped history

The [prefix fold radius](https://github.com/eliottcassidy2000/math/blob/cb336fdd1e838a0e01c43aac4d0c989e0537c12b/research/gilbreath_one_pass_exact_unit_height_radius_20261214.md) and the [binary suffix-mass test](https://github.com/eliottcassidy2000/math/blob/f9709104ff4ac250a0115092011b2add5dc82baf/research/gilbreath_terminal_fold_exact_suffix_mass_envelope_20261214.md) identify a concrete target for the next prime. A local repair of the skipped-prime countermodels is not enough: **even requiring the final step to take the immediate next prime, at the smallest possible positive gap, does not force height one if the older history can skip.**

## Two finite prime-labelled countermodels

```
2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 67, 101, 163, 239, 241
2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 89, 127, 163, 233, 313, 317
```
Each tape agrees with the consecutive-prime tape at every label modulo 8 and at **every situated difference cell modulo 4**, including the final wall. Every earlier exact wall height is 1. The first tape keeps the initial consecutive prefix through 53, then ends with **239→241**, a genuine twin-prime successor, yet its final apex is **17**. The second keeps the exact prefix through 71, ends with the genuine successor **313→317**, and gives apex **5**. Both final gaps are below their own preceding records (76 and 80). In both tapes every gap after the label 5 is at most 3 log² of its starting prime. The maximal ratios are approximately 2.9292 and 2.6979, respectively; this is a finite check, not a hypothesis about actual prime gaps.

The first tape's frozen terminal driver list is
```
76,14,14,6,2,0,2,2,2,2,2,0,2,2,2,0,2,2,1.
```
The very first driver dominates the entire even suffix plus 2; its excess is 18. Trial gaps 0 and 2 give 19 and 17. In the second fixture the virtual zero reaches 9. Thus the failure can be inherited from an earlier skipped history, even when the new physical gap is minimal. In contrast to the [large terminal replacement ray](https://github.com/eliottcassidy2000/math/blob/d5a830ae9cc80197dbcfb22501022f55be8ee4dc/research/gilbreath_endpoint_ray_exact_modulus_and_minimum_prime_suffix_20261214.md), the final prime in these two witnesses is not a large jump or a skipped successor.

The fixtures were found with a prefix search that prunes on the label mod 8, the new situated diagonal mod 4, and exact unit wall heights before the last step. No exhaustion or minimum historical splice length is claimed. Reproduce verification by trial division of every listed endpoint and every integer strictly between the final two, computing the first equally many true primes, and taking integer absolute differences row by row. The actual consecutive-prime prefix, not just the fact that the final prime is the immediate successor, is the ingredient a radius proof must use. This does not contradict Gilbreath.
