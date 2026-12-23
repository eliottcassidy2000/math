# Pass185 — close the ternary clique ladder through nine
Roots: binary-product-score-freeze-complement-reread-cost, circular-order-fixed-triangles-and-mobius-cut-obstruction, complete-mixing-minimum-multireads-triangle-residues. Independent pure math.

The exact minima for zero inner-product clique sizes 7 and 8 in Hermitian μ3 phase matrices are 44 and 56. Lower bounds from pass182: z7 requires n>=42 and n≡2 mod3 gives 44; z8 requires n>=56.

z7 witness: seven cyclic shifts of (0,1,2,0,0,2,1), plus these 15 columns and negatives mod3:
0101221
0001212
0011120
0101022
0122002
0120122
0112210
0122001
0121210
0112202
0110122
0101212
0011222
0120102
0012210
The 37-column external difference counts are (9,14,14) for each of all 21 pairs, direct replay. Add five clique matches to obtain (14,14,14).

z8 witness: label rows by F2^3, use three base columns
01221100
01212020
01202112
and all eight XOR translates of each, plus their negatives mod3. For the seven nonzero binary differences, base equal-pair histograms (3,0,0,1,1,1,1),(0,3,0,1,1,1,1),(0,0,3,1,1,1,1) sum to 3 per direction. Each translate contributes twice per named pair, hence six pair agreements before sign reversal. Full 48-column external counts are (12,18,18), verified on all 28 pairs; inside clique six more agreements completes every orthogonality.

Complete minima z=2..9: 2,5,14,20,26,44,56,65. The z8 witness's XOR cube is an exact chart for ternary partner information. This echoes Gauss's cycle-syndrome state and Shannon's named-coalition versus averaged staircase.
