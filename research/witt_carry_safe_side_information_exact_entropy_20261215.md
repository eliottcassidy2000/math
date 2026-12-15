# Maximum universally safe side information in the released carry product

Combine [Riemann's sharp residue cutoff](https://github.com/eliottcassidy2000/math/blob/34bd514c9eb01743d5e384f37ba3a99cfb2dff45/research/absolute_shtuka_release_carry_conditioning_exact_head_cutoff_20261215.md) with the all-radius bounds ([affine submask matching](https://github.com/eliottcassidy2000/math/blob/85bd3b1721d6ad8c53e4b9c140f24ac4e0a8592f/research/witt_carry_antitone_all_fault_thresholds_20261215.md), [Euclid's independent Newton proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cc950893f781850aa37088cc4e67bc6168e27ab0/notes/digit-lower-carry-named-bank-all-fault-thresholds-20261215.md)). The extra read in this note is external, not a map furnished by the Lean selector.

Let Y be uniform on [0,b)^D. Donors z range over [0,c)^D, with c−1≤b/2. A deterministic joint report R(Y) is *safe* if for every donor vector and every nonempty report fiber the conditional distribution of bits C_i=1_{Y_i+z_i≥b} has point masses coordinatewise nonincreasing. The donor is visible, so the condition also gives antitonicity after any arbitrary joint event in the exposed information. All binary fault radii then have the named-pivot bound.

## Exact information frontier

A fixed donor-independent report R has at most (b−c+1)^D distinct values, and at most
```
D [ log₂ b − 2(c−1)/b ]
```
bits of entropy under uniform Y. Both bounds are attained simultaneously. If the report is allowed to depend on z, the corresponding exact per-donor bounds are ∏(b−z_i) and D log₂ b−2 Σ_i z_i/b. For uniform independent donors, this gives the exact conditional report entropy D[log₂ b−(c−1)/b].

Proof of upper bounds: for z=(c−1,…,c−1), every nonempty safe fiber contains a raw point in the all-zero carry cell, which has exactly (b−c+1)^D raw points. For entropy, every prefix conditioning of an antitone law still leaves each next bit with probability at most 1/2; compare the two masses with matched suffixes. The chain rule and the binary entropy bound h₂(p)≥2p for 0≤p≤1/2 give H(C|R)≥2 E wt(C). Since C is a function of Y at fixed z, H(Y|R)≥H(C|R), so at the largest donor H(R)≤D log₂ b−2D(c−1)/b. The identical argument at fixed z gives the donor-adaptive bounds. The entropy statement is a bound on the actual information read, not merely on its alphabet.

Construction: pair each of the top c−1 middle values with a distinct bottom value below the largest-donor carry threshold, and leave the remaining bottom values as singletons. Read the block name in each coordinate. In a pair the low endpoint never carries for any donor, so every conditional bit is either fair or zero. The coordinates are independent within each full report fiber. At the largest donor there is one carry on each paired block, zero on singletons, so both bounds are exact. At fixed z, pair the top z_i values in its coordinate instead. No joint nonlinear deterministic read can beat this product pairing in either objective.

For the [released product M83622](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-zeros/src/P/M83622.lean#L86-L115), this is a test of how much middle information could be exposed while preserving all-radius suppression estimates. It does not identify which external reports are admissible in the original norm comparison. The partition into matched pairs is exact, not a statistical assumption on other arithmetic inputs.
