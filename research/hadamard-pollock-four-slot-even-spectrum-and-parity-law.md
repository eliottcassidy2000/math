# Leaving the single-axis chart fills the positive even correction spectrum

The [half-lattice axis theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/a00f92fb58443bf07e512204cf7fc26a5d6a0a2c/concepts/curvature-and-duality/pollock-half-lattice-pythagorean-correction-spectrum.md) excludes 18 from its particular tetrahedral exchange. With both moments still fixed but arbitrary four distinct positive indices in each tuple, every positive even tetrahedral correction is possible, including 18. Every positive multiple of 8 is therefore possible as an octahedral correction. Odd tetrahedral corrections require a complete parity exchange: one tuple entirely even and the other entirely odd. This criterion is also sufficient for the *parity* of the difference, not a claim that every odd magnitude is attained.

Put T(n)=n(n+1)(n+2)/6. In the two-pair move

    (a, a+3, c, c+1) -> (a+1, a+2, c-1, c+2),  c>=a+4>=5,

the first sum is visibly preserved. Squaring gives equal and opposite changes -4 and +4. Using T(n+1)-T(n)=(n+1)(n+2)/2, the total increase is 2(c-a-1), giving every even correction at least 6. The missing sizes 2 and 4 are the verified equal-moment pairs

    (1,25,28,46) <-> (2,19,35,44) : 24282 vs 24284
    (1,10,24,31) <-> (2,8,27,29)  : 8277 vs 8273.

At a=1,c=11 the two-pair move is (1,4,11,12) -> (2,3,10,13), with tetrahedral totals 671 -> 689 and octahedral totals 2092 -> 2164 (or reverse the move for a decrease). Octahedral sums change by four times the tetrahedral difference because O(n)=4T(n)-2n^2-n. These corrections are invariant under common translation, by the matching lower moments.

For the parity obstruction, write N_j for the number of indices congruent to j mod 4, and O=N_1+N_3. The square sum mod 4 fixes O mod 4. If O is the same in both tuples, comparing square sums mod 8 fixes N_2 mod 2 (all odd squares are 1 mod 8); comparing first sums mod 4 then fixes N_3 mod 2, hence N_1 mod 2. Since T(n) is odd precisely for n=1 mod 4, the difference is even. If O differs, the two possible counts are 0 and 4. The all-odd square sum is 4 mod 8, so the even tuple has odd N_2 and first sum 2 mod 4. The odd tuple has odd N_3 and odd N_1; its tetrahedral sum is odd while the even tuple's is even. This proves the exact parity equivalence.

For examples outside the multiples of 6, (1,25,47,61) vs (2,22,52,58) has matched moments (134,6556) and tetrahedral difference 9, and (1,43,61,85) vs (2,38,68,82) has matched moments (190,12796) and difference 11. These are exchange results, not coverage of either Pollock target.
