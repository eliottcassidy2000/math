# The exact affine-code plateau before elementary binary clocks stop

The [Reed–Muller envelope](https://github.com/eliottcassidy2000/math/blob/612aaa7229e3c8151315fe6271ad6f8c4b1482a9/research/hardy_rule90_elementary_binary_retained_reed_muller_envelope_20261214.md) is attained in its two highest nonzero degrees over the literal binary residue field. For H=(C₂)^k with k≥6, the exact retained zero-augmentation seed images are
```
comparison precision    retained code       cardinality
2k−6, 2k−5              RM(1,k)              2^(k+1)
2k−4, 2k−3              RM(0,k)              2
2k−2 onward             zero                 1
```
For k=5 the affine row at 2k−5 still holds (the upper bound requires r≥k). For e retained digits, the repetition and zero rows translate by 2(e−1), with all lower retained bits forced to zero there. The affine rows translate on the subspace of outputs divisible by 2^(e−1); without that restriction the preceding output bit may still be present. This uses the elementary [sharp stopping and scaling law](https://github.com/eliottcassidy2000/math/blob/3c26c674d305afe67dbad07aa929e5c03cb03be7/research/hardy_rule90_elementary_clocks_sharp_filtered_digits_all_primes_20261214.md).

**Construction for every affine seed.** A nonconstant Boolean affine function is the indicator of an affine hyperplane v+K. On the rank-(k−1) elementary subgroup K, take the [primitive constant-seed witness](https://github.com/eliottcassidy2000/math/blob/efc5883139c8b04be8d8f305c7d277e8a9dcb471/research/hardy_rule90_elementary_binary_clock_sharp_zero_stop_20261214.md): its zero augmentation is integral and its square is divisible by 2^(2(k−1)−3). Embed the group ring of K and multiply by the shift v, writing additively for the group label and multiplicatively for its basis element. Translation does not change the square's coefficient valuation (v²=1 in this group). The reduction is exactly the indicator of v+K and the witness passes r=2k−5. The constants use the existing rank-k witness and zero. The Reed–Muller upper bound gives degree ≤1 at 2k−6 and 2k−5 and only constants at the next two digits. This is a construction per seed; it does not assume the set of approximate solutions is linear.

**Higher degrees: exact deadline for individual flat indicators.** Suppose k−d≥4 and take a specific affine flat of codimension d. Embedding its rank-(k−d) repetition witness gives comparison exponent 2(k−d)−3. If 2(k−d)−2≥k, the envelope at this next exponent excludes degree d, so the deadline is sharp for that seed. The indicator has Boolean degree exactly d, by making the affine equations coordinate equations through an invertible affine change of basis. This identifies a family attaining the degree envelope without establishing that their sums all have lifts.

The binary-residue assumption matters for the entire affine code: an affine function with values in a larger residue field need not be a scalar times an indicator of one hyperplane. The flat-indicator construction and degree upper bounds still work there. These are marked cube codes, not a count of tournament isomorphism classes or a Gilbreath proof.
