# Maximum hidden shortcut on the odd parity boundary

2026-12-11. Use [Gauss's boundary defect rule](gauss_lean_parity_hidden_shortcut_boundary_20261211.md) for the q by q equal-parity mask at odd q>=7 and frozen core r=q-4. Hidden means the whole-wing switch cannot improve distance, but another switch can.

Let D=q(q-1)-|E| and let L_1 be the largest defect of a row or column, using maximum degree q-1. The best positive saving for a hidden mask is (q-1)-2(D-L_1). Hidden entails D>=q+1 by parity and L_1<=q-1. Thus the maximum hidden saving is exactly q-5, attained precisely when D=q+1 and one row or column of E is empty. The next argument gives equality witnesses for every q and counts all of them.

In the complement H of a row-type equality mask, a full row contributes q holes and the remaining rows contribute q+1. Every row is odd, so exactly one of the remaining q-1 rows has three holes, and every other row has one. Having a full column as well would use 2q-1 holes as its union with the full row; all row and column parities there are already odd. The two additional holes needed to reach 2q+1 would have to form an even bipartite graph of size two, impossible. Thus row type and column type are disjoint.

Choose the full row, the three-hole row, and its three column labels. Each column label in that triple must occur an odd number of times among the q-2 single-hole assignments; all other labels must occur evenly. Therefore the exact number of maximal hidden masks is

    2 q (q-1) C(q,3) (q-2)! [z^(q-2)] sinh(z)^3 cosh(z)^(q-3).

The coefficient is positive: give one singleton to each marked column, then pair the remaining q-5 arbitrarily. At q=7 the number of ordered singleton assignments is 3*(5!/3!)+4*(5!/2!)=300, giving **882,000** maximal hidden masks of saving 2. These are not the 52,969 third-distortion extremizers counted in [the separate census](kaczynski_rule30_exceptional_switch_mask_count_20261211.md): the latter compare ratios and need not fail the whole-wing test.
