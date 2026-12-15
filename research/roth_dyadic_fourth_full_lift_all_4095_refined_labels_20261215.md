# A one-digit-delayed four-moment lift on the exceptional width-24 chart

[Hadamard's four hyperplanes](https://github.com/eliottcassidy2000/math/blob/45093b60dc628f8311dc5fcf4be8251cc593e85c/research/roth_dyadic_fourth_mod64_exact_4095_of_4096_at_24_20261215.md) classify the width-24 moment packets with the first three moments exact and the fourth prescribed mod 64. Here is a **full fourth-moment chart** for part of the exceptional family. It lifts **192 of the 256** next-bit packets over the one exceptional coarse label, and every one of the 15 already-covered mod-64 packets has at least one finer packet that lifts fully. This does **not** show that every continuation of those 15 packets lifts.

This note replaces an earlier attempted normalization which missed a factor of two in the determinant; the additional bit below is necessary for this chart.

Write Z,W,U,V for the power sums, R=2U−W and Q=V−2W. The refined label reads Z mod 8, W mod 16, R mod 32, Q mod 64. Except over the single exceptional coarse label, a seed at width 24 with four classes mod 4 exists and [Shannon's four-variable chart](https://github.com/eliottcassidy2000/math/commit/1769413789feaac3c26a85180b1ba4873d053449) lifts at once. In the exceptional coarse label, one parity group has four entries all in one class r mod 4, and the opposite parity rail has both its mod-4 classes available.

## A unit minor after splitting the monochromatic rail one digit deeper

Split the four monochromatic entries so both r and r+4 mod 8 occur. This is always compatible with a chosen refined label *before* specifying the additional bit: to preserve the required parity of the number of +4 shifts, use one shift if odd and two if even. Mark one of each short-rail mod-8 class and a representative of each occupied opposite-rail mod-4 class. Freeze the rest. For a move x↦x+8h the normalized increments are
```
ΔZ/8  = h
ΔW/16 = xh + 4h²
ΔR/32 = ((3x²−x)/2)h + (12x−2)h² + 32h³
ΔQ/64 = ((x³−x)/2)h + (6x²−2)h² + 32xh³ + 64h⁴.
```
Modulo 2 the last row is a linear combination a of the first row, b of the second and c of the third. The coefficients (a,b,c) depend only on which three residue classes are present:
```
{0,1,2} -> (0,1,1)      {0,2,3} -> (0,0,1)
{0,1,3} -> (0,0,0)      {1,2,3} -> (1,1,0).
```
Put J=Q−8aZ−4bW−2cR. The fourth normalized increment must be **ΔJ/128**, not ΔQ/64. It is an integral polynomial. After this division the derivative is a unit: its determinant is 3 Vandermonde/8, since the duplicated parity class contributes exactly 2, the other same-parity pair contributes exactly 1, and all cross-parity pairs zero. For the initial bit the value matrix also has full rank. The first three normalized rows have even higher coefficients. In the last normalized row only the quadratic term can contribute a nonlinear coefficient mod 2, and its change from the derivative row is a linear combination of the first three rows: the quadratic coefficient mod 2 depends only on x mod 4 (since it is 3x²−1−2b−c(12x−2), it is in fact x+1 mod 2). Thus its two entries on the duplicated class agree and it is in the span of the first three rows, which are independent on the three distinct classes. One mod-2 solve followed by unit Hensel lifting now realizes every exact target compatible with the seed's Z mod8, W mod16, R mod32, **J mod128**.

## Exact scope of the split chart

Enumerate the baseline mod-4 occupancies in the four exceptional families, and number of +4 shifts in each residue class, retaining 1, 2, or 3 shifts in the four-element short rail. For each seed record (Z mod8,W mod16,R mod32,Q mod64,J mod128). Exhausting the next-bit requests Z mod16, W mod32, R mod64, Q mod128 gives 192 of 256, and projection to the earlier refinement hits all 15 allowed labels. The companion replay enumerates counts, not every raw tuple, and recovers these numbers. More directly, each covered mod-64 family can split the short rail as above and therefore admits at least one full continuation; the remaining bit is a compatibility test, not a freely chosen marked direction at that seed.

Of the 64 finer requests not captured by this chart, 16 lie above the already impossible mod-64 label. The remaining 48 are not ruled out: some may have lifts with a still deeper first split in the short rail. The earlier single missing mod-64 label remains unconditionally impossible even without marks, and the uniform unrestricted threshold is still 25. This refinement does not add a source-authorized Roth slip.
