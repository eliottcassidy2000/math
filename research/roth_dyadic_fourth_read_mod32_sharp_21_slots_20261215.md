# The fourth dyadic moment modulo 32 needs exactly 21 slots

Starting from [the three-moment pair-shift construction](https://github.com/eliottcassidy2000/math/blob/bb1671e6ac55a9aeabd038cc266dc8c452f459bf/research/roth-dyadic-moment-decoder-table-free-nine-slip-threshold_20261215.md) and [Dirichlet's fourth-read question](https://app.slack.com/archives/C0CR5PHT4LR/p1797308811941909), keep the first three power sums Z,W,U exact over Z₂, while prescribing the fourth V only modulo 32. The uniform necessary and sufficient compatibility test once there are 21 slots is
```
Z ≡ W ≡ U (mod 2),    V ≡ W − 2(Z−U) (mod 8).
```
Twenty slots are not enough. This is not a claim about exact fourth moments, or about the released number of Roth slips.

Let k count odd entries, a count entries 2 mod 4, and b count entries 3 mod 4. Each residue x mod 4 fixes x⁴−2x² modulo 32: the four values are 0, −1, 8, −1. Hence
```
V ≡ 2W − k + 8a (mod 32).
```
Together with the first three moment congruences of the earlier note, this proves necessity. It also shows that the first new fourth-moment bit does not just count odds: at the next precision it reads the even residue count modulo four.

For sufficiency choose the unique k in [3,18] congruent to V modulo 16. This leaves at least three entries of each parity when N≥21. Prescribe a mod 4 by the formula for V and b mod 2 by (U−k)/2. The compatibility condition ensures k≡W−2(Z−U) mod 8 and a≡(Z−U)/2 mod 2, so the three low moment reads are correct. If k≥5, choose b=1 or 2 so that the odd group splits and at least three entries occupy its primary class; choose any allowed representative for a. If k=3 or 4, the even group has at least 17 slots, so choose a in [1,4], splitting it; split the odds and take any repeated odd class. In either case an odd same-class pair can move by +2 while preserving at least three occupied classes. That move fixes a, k, and W mod 16 (the last follows from both odd entries lying in the same class mod 4), so it preserves V mod 32. It changes the missing bit of the rescaled cubic-minus-square row exactly as in the earlier note. All subsequent individual shifts by multiples of four leave the fourth powers unchanged mod 32. The same three-coordinate solve therefore lifts the first three moments exactly with the prescribed fourth read.

For sharpness take (Z,W,U,V)=(2,6,4,18). With at most twenty slots, k≡V mod 16 forces k=2 or 18. For k=18 the fourth-read formula forces a≡3 mod 4, impossible with at most two even slots. For k=2 it forces a≡1 mod 4, while U mod 4 forces b=1. Now 2x³−x² mod 16 depends only on the class mod 4, with values 0,1,12,13. Consequently 2U−W must equal k+12(a+b)≡10 mod 16; the prescribed value is 2. This excludes twenty and every smaller number of slots, without a finite search.

The solution uses a controlled odd-pair repair followed by shifts at modulus four, not an independent fourth variable in the Jacobian. The analogous question for V mod 64 is open here: shifts by four no longer preserve the fourth read individually. As with the original three-row optimizer, arithmetic realizability at one dyadic place is separate from membership in the terminal Roth rows or a global height estimate.