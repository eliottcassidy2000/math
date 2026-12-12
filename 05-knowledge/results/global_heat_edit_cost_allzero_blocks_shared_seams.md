# Shared outgoing marks save edits across all-zero blocks

[The two-edit unmarked theorem](four_orbit_heat_exact_digit_covering_radius_two.md) and [Shannon's fixed-outgoing theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/574d3289351b46ff7c0cf7153468b111a981f16d) distinguish the cost of one inspected block. If only the final outgoing residue of a chain is prescribed, resetting every internal mark can be wasteful.

Consider any additive digit clock whose alphabet can realize every group increment, with nonempty positive and negative classes and with initial residue 0 neutral. Start from an all-zero word partitioned into k consecutive blocks, each of length at least three. Require each block, using the **same running residue through the whole word**, to contain equal positive numbers of plus and minus hits. Require the final residue of the word to be 0, but place no condition on the internal seam residues. The exact minimum number of digit substitutions is
```
3                                           if k=1,
k+2 + # { j : 2 ≤ j ≤ k−1 and block j is odd }   if k≥2.
```
By comparison, forcing the outgoing residue of every block to remain 0 costs exactly 3k.

## Lower bound from the necessary transitions

A changed digit is required whenever the residue changes, since the old digit is zero. In particular each sign-class change costs at least one digit substitution. The first block starts with neutral incoming residue and has both active signs, so it needs at least two changes. The last block must visit both signs and end neutral, so it needs at least two changes regardless of its incoming state. An even internal block needs at least one change to visit both signs. An odd internal block needs a neutral residue as well (its two equal active counts contribute even total length), so it visits three distinct sign classes and requires at least two changes. These lower bounds sum to the formula for k≥2. A single block with both ends neutral requires at least three.

## Achieving all the bounds at once

Choose one fixed representative of each active sign. In the first block place the neutral residues first (one if its length is odd, none if even), followed by positive and then negative runs of equal length. It ends active and uses two changes. In each internal block, start with the inherited active sign, then insert one neutral digit if necessary for parity, and finish with an equal-length run of the opposite sign. Thus its outgoing sign alternates and it attains the bound of one or two. For the final block start with its inherited sign, use an equal-length run of the opposite sign, then place the neutral run last: use one neutral if the length is odd and two if even. The length bound guarantees both active runs are nonempty, and exactly two changes suffice. Every run transition can be written by one edited digit because all increments are available; unchanged positions within runs keep their original zeros. The single-block construction is the same with one added transition out of the initial neutral state.

When every internal seam is mandated to be 0, the single-block argument adds to 3k. Thus the saving is caused by carrying the active sign across the seam, not by shortening the neutral guard inside any isolated block. This is a fixed all-zero input theorem; it does not assert an optimal global radius for arbitrary concatenated inputs.
