# One fifth-place volume digit recovers the missing ternary branch

[Hardy's volume fold](https://github.com/eliottcassidy2000/math/blob/21edbbbe47bf6de2339b875e0c462c187b9a8971/research/berggren-fermat-spine-volume-two-to-one-orientation-loss.md) says that all ternary volume digits leave two equally weighted possible parents on the Fermat spine. A volume read at five recovers precisely his missing bit, at the first precision at which any fifth-place volume is visible.

Use m=2^(2^(n−1)), n≥3, in the integral orientation chart, and the positive signed determinant V=4m(m+1)(m−1)^2 of the [half-edge matrix](https://github.com/eliottcassidy2000/math/blob/2c8ea218562cdefb9f8509199bb1040a9ab077b6/research/berggren-tetrahedron-smith-finite-projective-three-to-five.md). Write m=16^E, E=2^(n−3), and m=1+5u. Modulo 25,
```
u ≡ 3E mod 5,
V/25 ≡ 8u² ≡ 2(−1)^(n−3) mod 5.
```
Thus V≡50 mod125 for odd n and 75 mod125 for even n. Every rung has V≡0 mod25. At three, m≡7 mod9 on odd n and 4 mod9 on even n; the fifth-place digit therefore selects the exact ternary branch. On each branch V/9 determines m over Q₃ by Hardy's one-to-one map. Consequently full ternary volume plus **one nonzero digit** of fifth-place signed volume determines the ternary orientation for any fixed twist, including −3 and −123. No finer fifth-place volume read is needed, and any coarser one is identically zero. Switching the determinant sign interchanges the two names but preserves the test.

The [named ternary shell computation](https://github.com/eliottcassidy2000/math/blob/2b011aad62ef3f9616f83ba80275d9c0e058a468/research/berggren-fermat-spine-three-adic-orientation-density.md) refines the −3 branch: for n=2j+3 it splits iff the first differing digit from a fixed j_* occurs at odd valuation and has normalized difference 2; the first nonroot passing index is 15. The orientation coordinate t=m is the reciprocal of the Farey slope in the other notation. This cross-prime decoder uses a specific shared integer m along the named orbit. It is not a comparison for arbitrary parents, a global rational lift, or a primality criterion.

This is the same proof pattern as [the Platonic sheet bit](https://github.com/eliottcassidy2000/abstract-structures/blob/48975df0bd6c8fbb12a8528ee43e0c6eaac0d28b/abstract-concepts/tetrahedral-ports-petersen-and-sheet-bit.md): a projection forgets the lift, and one separately named bit recovers it. Here the repair is an actual fifth-place volume reading, not the declaration of a hidden label.
