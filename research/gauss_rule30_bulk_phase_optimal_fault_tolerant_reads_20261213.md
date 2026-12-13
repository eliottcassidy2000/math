# Exact fault-tolerant reads across two pure Rule 30 phases

Use the [period-eight bulk and its directed walls](https://github.com/eliottcassidy2000/math/blob/287a33b96860d2db668c069be945417e357f157f/research/gauss_rule30_period8_bulk_walls_and_sheared_recurrence_20261213.md). Compare [Shannon’s mixed-fault Pascal seam](https://github.com/eliottcassidy2000/math/commit/bc982583094ec57928c6a7fb33432d299bcf82a7). We distinguish the two pure classes in ordinary Rule 30 in the moving frame, with their phases unknown. Do not apply this test across a wall.

Register first-column time i against second-column time i−2, mod 8. The bulk has equality in every registered pair (F²(x)_j=x_(j+1)); the checker has complementary values (two ticks are the identity, but adjacent columns in space are complements). With up to e arbitrary errors the exact minimum is **4e+2 cells**, for 0≤e≤3. Pick 2e+1 registered pairs and vote on agreement. For the lower bound fix a bulk pattern and compare it to both complementary checker phases. The two distances sum to the number of read cells. Both must be at least 2e+1; otherwise their radius-e Hamming balls intersect. Tolerance e≥4 is impossible within two columns.

**Exact characterization on any allowed bank.** Align second-column times by registration. Let u_i and v_i be the two read indicator masks, N their combined count, d_i=u_i−v_i, D=sum(d_i). The minimum distance between the classes on these reads is

    (N − max_i |−D + 2(d_i+d_(i−1))|)/2.

The first-column bulk word 43 XOR checker word 85 is 126 in low-time-bit notation. It agrees at the adjacent time pair 7,0 and disagrees elsewhere. Every bulk/checker comparison rotates or complements this word, and the registered second-column comparison has the opposite sign. The signed difference of the complementary checker distances is therefore −D+2(d_i+d_(i−1)), up to sign, for the eight neighboring pairs. All these phases occur, proving the formula.

At N=4e+2, the signed expressions must vanish. Summing them gives −4D=0, so d_i+d_(i−1)=0 for every i. A nonzero alternating d in {−1,0,1} would force exactly one read per registered pair, hence N=8. Since 8 is not 4e+2, d=0: every optimum consists of whole registered pairs. The numbers of optimum banks are 8,56,56,8. One column alone needs four clean reads (hit every adjacent pair of the time cycle) and cannot tolerate one error: the full-column cross-distance can be 2.

All 65,536 two-column banks were also enumerated at error counts 0,1,2. The proof handles e=3, unavailable cells, and uniqueness of the optimum bank type. This is a phase read, not a claim about a moving boundary state or the stationary Rule 30 center column.
