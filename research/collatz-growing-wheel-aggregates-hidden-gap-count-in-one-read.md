# A growing odd table modulus reads the hidden gap count without reading the packet bits

The [fixed-wheel lower bound](https://github.com/eliottcassidy2000/math/blob/1ef01c68469cba7a4f1a8da5c2efd9fb9ff91a9d/research/collatz-fixed-wheel-interior-queries-linear-gap-loss-lower-bound.md) and [interior ternary suffix decoder](https://github.com/eliottcassidy2000/math/blob/595f032d0548a42157e6793d244cd3d45c1306a4/research/collatz-interior-ternary-checkpoints-exact-gap-bit-slots.md) concern fixed moduli or suffix reads. Here a **single growing prime-to-six modulus** aggregates the count exactly in a related same-slope packet bank, using one endpoint residue after a common boundary receipt. The bits themselves need not be recovered. The construction provides genuine finite paths on both signs, with a nonnegative bare multiplier throughout, a bounded final surplus, and a number of unknown broken gaps proportional to the total lag when all switches are on. It is not a fixed-seed-infinite-orbit result.

## Choose a modulus where the common slope becomes one

Use A=(1,3), B=(2,2) with numerators 9x+5s and 9x+7s over 16. Choose an integer ell>=2 with ell not congruent to 1 modulo 7. The two macro types are
```
U = A^ell,
V = B^(ell−1) A .
```
Both have 2ell odd updates, 4ell shortcut steps, and common multiplier 9^ell/16^ell. A V instead of U creates exactly 2(ell−1) broken gaps internally: there are ell−1 B packets, each with two even halving depths; A packets have none. In the macro numerator the difference of their constant terms is
```
Delta = 18s (16^(ell−1)−9^(ell−1))/7.
```
This follows by summing the geometric carry difference 2s over the first ell−1 packets and then appending the common A.

Choose Q=16^ell−9^ell, an odd number coprime to 3. The signed slope is one modulo Q. Moreover Delta is a unit modulo Q: the gcd of 16^ell−9^ell with 16^(ell−1)−9^(ell−1) is 16−9=7 by the coprime consecutive exponents. After dividing the second quantity by 7 it is nonzero modulo 7, because the geometric quotient is congruent to (ell−1)·2^(ell−2). Denominators 16^ell are also units modulo Q.

For H consecutive macros with choice bits eps_i, let x be the height at the start of the macro bank and y the height at its end. Write c_U for U's affine intercept modulo Q, and c_D=Delta/16^ell. Then
```
y−x−H c_U == c_D sum_i eps_i (mod Q).
```
Choose the least compatible ell with Q>H. The one residue gives the exact count in [0,H] and thus the exact number of broken gaps; log₂ Q=O(log H). One can instead fix x modulo Q in advance using CRT, so that only the ending mark is read. The table order 4x+s is equivalent to the height modulo Q, since Q is odd. This read genuinely aggregates bits: it is invariant under their permutations and cannot distinguish two different placements of the same number of V macros.

## Finite no-contraction guards are compatible

Put alpha=log₂/log₃. After each packet there is a surplus debit delta=4alpha−2>0. The partial surpluses within either packet, with parity words 1100 and 1010, never go below its final debit. Prepend ceil(H ell delta/(1−alpha)) consecutive one-halving odd hops; they add 1−alpha each, just enough to pay for all later packets and keep final surplus in [0,1−alpha). Since the common head has unit multiplier mod Q, the seed residue can enforce any desired macro-boundary residue. The dyadic parity cylinder (including the final odd guard) is compatible with this independently by CRT. Choose a sufficiently large positive seed on that progression for each word. This yields genuine finite paths. If all macros are V, the 2H(ell−1) gaps are a positive fraction of the total shortcut lag. The modulus depends on H and on the chosen packet family; it does not contradict any fixed-wheel lower bound.

Archive transfers: [silent-swap CRT reservoirs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-silent-swap-coprime-gluing-by-separated-reservoirs.md) motivate preserving the desired difference instead of washing it out; [weighted pair-orbit integer splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/weighted-pair-orbit-integer-split.md) suggests choosing a slope-one quotient; [named return gcd certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) suggest checking the gcd of the carry with the new read, not merely the multiplier.
