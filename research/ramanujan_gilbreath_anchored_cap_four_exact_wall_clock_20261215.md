# An exact cap-four wall clock at prime 2

A [three-or-smaller cap plus a nonextreme leaf](https://github.com/eliottcassidy2000/math/commit/d87fd1464ce47a8967babd0feb47b5ca6b5ea1e9) can exclude a bad odd apex. On a row anchored at prime 2, a one-step stronger statement is available because *all the other entries are even*.

Suppose a supplied finite row begins with 1 and every next height lies in {0,2,4}. Consider its entire descendant leading column until the row is exhausted.
- If the first nonzero off-wall height is 2, or all off-wall heights are zero, every leading entry remains 1.
- If the first nonzero off-wall height is 4 at index j (index 1 is immediately after the leading 1), the first failure is exactly j folds later and is exactly 3.

**Proof.** The off-wall suffix evolves without the leading column. Divide it by two, so its seed is in {0,1,2}. At fold j−1, the first off-wall cell has a source prefix of length j. By the [binary top-height hull law](https://github.com/eliottcassidy2000/math/commit/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7), it can be 2 in those units only if the prefix has no 1. Before the first nonzero seed all those first cells are 0; when that seed is 1, it prevents height 2 in its own and every longer prefix. When that seed is 2, its endpoint Pascal coefficient is one, so that first offending cell is exactly 2. In original units the leftmost recurrence is u↦|u−b|, with b the first off-wall cell. For u=1, b=0 or 2 preserves 1, while b=4 sends it to 3. This proves the stated clock.

Cap four is a sharp boundary for this particular first-nonzero rule: (1,2,6) begins with off-wall height 2 but reaches apex 3 because the two off-wall entries first fold to 4. No argument here bounds a full prime row by four.

**Anchored use.** For the actual prime sequence the ordinary parity is always odd at the leading entry and even elsewhere. Thus proving a previously checked row prefix is at most four and that its first nonzero off-wall height is 2 advances the certified wall over its whole remaining cone. An all-even interior cone elsewhere has no leading 1, so it cannot be used as this anchored certificate. Similarly if a prefix is capped at three, the nonzero check is unnecessary. Heraclitus’s [interior cubic prime windows](https://github.com/eliottcassidy2000/each-problem/commit/10c19103a52fc1a2eb2c03948e3303d4e967a0bc) remain compatible with this result.

No uniform cap on these prefixes, nor the full Gilbreath conjecture, is asserted.

**Prime-prefix checks.** I sieved and folded the first 100, 1,000, and 10,000 primes (ending at 541, 7,919, and 104,729). The first depth with off-wall cap at most four was 9, 29, and 59 respectively; the first nonzero off-wall entry was 2 at index 7, 1, and 6. The first cap-two rows came later, at depths 11, 35, and 65. All leading entries were checked up to those depths, so the cap-four rule is enough to certify each entire remaining finite prefix. These finite examples give no bound as the prefix grows.
