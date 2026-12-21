# Five guards preserve both observed upper theta phases

The [actual-prime theta](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md) is not itself additively placed. One of the [minimum two-cell wheel repairs](https://github.com/eliottcassidy2000/math/blob/d82b2b9d3871898a9426d3eb6f4c1157496ee3f0/research/hadamard-gilbreath-prime-theta-four-guards-phase-repair.md) keeps both newly observed upper phases and copies them to the lower row:

    1591  691  271
    1591  691  271   (mod 2310).

That exact chart has an additive composite-guard lift with **five guards**, and its sharp guard ceiling is **29**. Four guards cannot work, because even permitting different menus at each corner [four guards on an additive chart force all six wheel phases to 271](https://github.com/eliottcassidy2000/math/blob/90aa1fb963e09aeffbe65885cfc0df589455a6b2/research/hadamard-gilbreath-theta-optimal-guards-force-wheel-phase.md). Since five distinct primes above 11 are required and the fifth is 29, the lower bound on the ceiling follows. The first four primes 13,17,19,23 can be kept and the fifth can be **any** prime above 23.

## Phase certificates

Use tape order `3263453436,3263615436,3263435436,5423453436,5423615436,5423435436`. For 13,17,19,23,29 the phase vectors, on rows in that order, are

    (10,10, 1,16,15)    (1,15, 1,16,10)    (1,5, 1,16,18)
    (10,10,13,16,15)    (1,15,13,16,10)    (1,5,13,16,18).

Top-minus-bottom is (0,0,7,0,0) modulo the respective guards. The unguarded offsets after applying the *repaired* wheel, in the same corner order, are

    16 18 30 42 58 72 76   | 12 18 36 48 70 76 | 12 18 40 46 76
     6 16 30 42 58 72 76   |  6 12 36 48 70 76 |  6 12 40 46 76.

Each listed offset strikes a zero under at least one guard, and all eleven retained offsets at each corner avoid every strike. For p=31 replace the first-column phase at 17 by 13 (both rows), the third-column phase at 23 by 6, and the last coordinates by (4,14,17) on both rows. For p=37 keep the first four coordinates except for changing the third-column phase at 23 to 6, and use last coordinates (2,26,35). For any p≥41 use that same first-four setup and last coordinates (−72,−48,−76) mod p. Those last phases hit one indicated hole in both rows. They cannot hit a retained offset: any nonzero offset difference is even with magnitude at most 78, so it cannot be divisible by an odd p≥41. The corresponding row differences stay unchanged.

For the 66-form CRT family, at any remaining prime up to 66 choose a common safe phase. One may use 271 mod p if safe and otherwise any residue avoiding the union of the selected offsets. That union has 14 or fewer entries; every remaining prime is at least 29. At larger primes the total number of forms is below p. Hence an additive family with every skipped position guarded is admissible, but simultaneous primality is still conditional. The repaired lower roots in phases 1591 and 691 are not assumed to reproduce the original observed prime roots.
