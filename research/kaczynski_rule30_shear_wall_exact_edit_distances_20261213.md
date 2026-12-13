# Exact wall-location distances for the ordinary time-eight Rule 30 shear

Start with [Gauss's two-sided core and directed wall census](https://github.com/eliottcassidy2000/math/commit/287a33b96860d2db668c069be945417e357f157f), [pure-sector registered reads](https://github.com/eliottcassidy2000/math/commit/adf05ddbd0814e06dc9a3db82853b2afeb14af30), and the [anchored-front atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4795130f50d20eaeb023664eccbeb2c8442cc7df). The new result gives the exact edit metric of all wall positions with the same two tails, and the smallest number of extra clean anchor bits after taking the complete shear difference. This is the ordinary right-moving-frame Rule 30 time-eight sector, not the stationary center or an arbitrary time divisor.

Pack the eight temporal bits of column j into C_j. Write R for rotating a temporal column forward (reading old bit i+1 at new bit i), and
`E_j = R² C_j XOR C_(j+1)`.
For either directed wall let L be the column of the first full nonzero E_j. Use phase s=0 for the words below, and R^s on every column for the other phases.
```
bulk wall: left cyclic 43,202,178,172, with C_L=202;
           C_(L+1), C_(L+2), ... = 77,138,117,170,85,170,85,...
white wall: C_j=0 for j≤L;
            C_(L+1), C_(L+2), ... = 255,85,170,85,...
```
Then E is a literal step from 0 to 255 with a short puncture immediately to its right. At offsets 1,2,3 after the step, the bulk wall's missing masks are 38,40,8 (weights 3,2,1); the white wall has missing mask 85 at offset 1 (weight 4). All other right masks are complete. These follow by taking the XOR of the adjacent displayed words with the first rotated by two.

**Information cut.** For a wall, E alone gives the entrance L, which wall type occurred, and the full wall phase. The mask 38 has no nonidentity rotation stabilizer (its weight is odd); 85 has exactly the required distinction between its two phases. For E everywhere 0, the raw tape could instead be any of the eight phase-marked bulk waves or the white word. Four extra clean binary cell reads are necessary and sufficient: the raw first-column set is `{0,43,149,202,101,178,89,172,86}`; times `0,1,2,4` give distinct outputs on those nine possibilities. For E everywhere 255 one additional bit distinguishes the two checkerboards. These are conditional anchor budgets when all of E is known without error.

## Exact distance table

Measure raw distance by the sum of differing cells on the full eight-tick strip; measure shear distance in the coordinates E. For different left or right raw tails the raw distance is infinite. For two distinct walls with the same raw tails, write d>0 for their entrance separation. Up to common translation and rotation the second phase is then forced:

- White: every d is possible, second phase s≡d mod 2.
- Bulk: d must be even and second phase s≡2d mod 8. Equality on the left forces exactly that phase, because R² is one advance in the four-cycle and the odd rotations exchange its two necklaces. Equality on the right then forces d even.

With those constraints,
```
walls   d                  raw distance     shear distance
white   1                  12               16
white   d≥2                4d+8             8d
bulk    2                  16               22
bulk    even d≥4           4d+6             8d
```
Thus the full clean-tail wall code uniquely corrects five arbitrary raw-cell errors for white, and seven for bulk; at six and eight respectively the closest pair has a midpoint ambiguity. These numbers concern locations free to vary, with the same eventual tails (tails remain determined if only finitely many raw cells are corrupted). If *shear-coordinate* bits are independently corrupted instead, the same-tail wall distances give seven and ten guaranteed corrections. A raw cell fault does not act as one shear-coordinate fault: away from an external cut it toggles two neighboring readings on a registered lane.

**Proof of the raw column sum.** The white wall has weight 8 at offset 1 and exactly d additional weight-4 columns. They are offsets 2 through d+1. Indeed before the second wall the checkerboard is compared to white; at the delayed all-one column a checkerboard also disagrees in four bits; from its next column onward the checkerboards agree. For the bulk wall at d=2 the differing masks, starting at offset 1, are 255,38,161,2,2, of total weight 16. At even d≥4, offsets 1,2,3 have weight 8,3,5: the second wall is still in its common bulk tail there. Offsets d,d+1,d+2,d+3, where the left wall has become checkerboard, contribute 2,2,1,1 in either permissible phase, since the d even condition makes the checkerboard the same after rephasing. Between these windows there are d−4 offsets in a pure checkerboard-versus-bulk comparison; each adjacent pair contributes 8 (R² advances the bulk and fixes the checkerboard word at that site, while the checkerboard reverses at the next site). Summing gives 22+4(d−4).

**Proof of the shear distance.** The perfect step alone gives 8d. For d≥2 white or d≥4 bulk, the punctures at the left wall subtract exactly their total weight inside the step discrepancy, and the punctures at the right wall add that same total weight beyond it. For the overlapping cases d=1 white and d=2 bulk, direct XOR gives, respectively, weights 8,4,4 and 8,5,2,4,2,1. This argument uses both the cyclic time mark and the spatial entrance mark; counting spatial necklaces alone loses phase equality.

## Three archive transfers

- [Golay opposite carries](https://github.com/eliottcassidy2000/math/commit/75bd4b3ffd23464b232571dc9269fe71313b128e): opposite signed totals need not have the same local supports. The shear puncture cancellation is exact only when the wall translates far enough that the punctures no longer overlap.
- [Odd-prime Pascal Smith profile](https://github.com/eliottcassidy2000/math/commit/d8c05152dfd50b26f4981b4619f506600b8e4b0d): distinguish what survives a change of coordinate from the local rank/thickness data it discards. The shear profile classifies all walls, but not all periodic states in its kernel.
- [Marked integral Kummer overlap](https://github.com/eliottcassidy2000/math/commit/8b95a17aaea5e77701695dccaf9b2224ecff8ec9): a common mark carries compatibility through all charts. Here the four-bit clean anchor is the minimum extra mark for the zero profile, not a general claim about arithmetic comparison objects.
