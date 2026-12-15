# Twenty-five is sharp even for unrestricted four-moment dyadic representations

This upgrades [Shannon's 25-slot marked-chart theorem](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md). Every label realized by an arbitrary finite 2-adic tape has a four-residue seed and full lift with 25 slots, by that theorem. Here is an **unrestricted** lower bound: one admissible moment tuple cannot be realized with 24 entries, even when all four moments are needed only modulo 64. Thus the uniform full four-moment bound is exactly 25, not just the count for the four-marked method. Alongside the [mod-32 result](https://github.com/eliottcassidy2000/math/commit/9cff0ee1271c8e39337706d95c8941025b29e3d7), this shows the exact threshold increases from 21 to 25 at the next fourth bit.

## The target has a legal label

Use (Z,W,U,V)=(4,4,0,52), for the first four power sums. Its label (Z mod 4, W mod 8, (2U−4Z+W) mod 16, (V−2W) mod 32)=(0,4,4,12) is the same as (8,12,20,36), realized by four 1s and two 2s. Therefore the 25-slot theorem gives an exact 2-adic realization of the displayed target, with all four moments exact.

## A further bit eliminates all unmarked seeds at length 24

Write n for the odd count, b for the number of 2s mod 4 and h for the number of 3s mod 4. The fourth moment gives n≡4 mod16, so the only counts are 4 and 20. The label gives the following occupancies (these are necessary for *all* representations, not just marked ones):
- At n=4, b≡2 and h≡0 mod4, so all four odds are 1s or all four are 3s.
- At n=20, b≡0 and h≡2 mod4, so all four evens are 0s or all four are 2s.

Indeed J=V−2W≡−n+8b mod32 fixes b mod4, and I=2U−4Z+W≡−n+12b+4h mod16 then fixes h mod4. On each of the four possible residue subsets, a different *coupled moment* is constant mod64 when an input is changed by a multiple of 4. In the following rows the middle display is the per-input polynomial, and the last column is its sum forced by the occupancy:
```
 n=4,  odds all 1:  x⁴−4x³                → 20  mod 64
 n=4,  odds all 3:  x⁴−4x³−4x²           →  4  mod 64
 n=20, evens all 0:  x⁴−6x²−8x           → 28  mod 64
 n=20, evens all 2:  x⁴−2x²               → 12  mod 64
```
To check constancy, substitute x=r+4h in each stated polynomial and reduce mod64 for the three permitted r (or use h²≡h mod2). The constants can then be summed at the baseline digits. For example the third row has baseline −13 at 1 and 3 at 3, giving −13·20+16h≡28; the fourth has −1 at both odds and 8 at 2, giving −20+32≡12.

At the target the corresponding four sums are 52, 36, 60, and 44 mod64. Each fails the occupancy-specific constraint by 32. This excludes all four patterns. Padding by zero shows that 24 or fewer never suffice uniformly. Unlike the previous sharp marked-chart obstruction, the argument excludes tapes that omit a mod-4 class: it expressly tests each such tape using a different coupled read.

This finite moment theorem does not grant 25 actual shallow slips or add a source-admissible outer operation. The [outer divided-jet packet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12bd8726fc0ab9bd4e0a4833a270d8972bcf60fa/sources/fermat-roth-outer-vertical-packets-and-mixed-jet-carry.md) is a separate, source-constrained marked read. An exact correlated obstruction in this tape model is not an arithmetic bound for the released Roth selector.
