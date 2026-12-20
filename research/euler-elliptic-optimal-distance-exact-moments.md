# Exact distance moments for equal-price elliptic optima

Use [the factorized distance law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md) for two independent uniform labeled equal-price optima with exact Frobenius and translations by H. In units of |H| the mean distance is W/2, W=11935/|H|, by global reversal symmetry in either tournament. In subgroup order G,C31,C5,trivial, the exact variances are

    (6131, 151191, 1159527, 6848587)/20.

These are the labeled moments before folding the distance by reversal.

For the mixed displacement twenty-cycle take independent uniform cyclic intervals of lengths 9,10,11. For one interval write Y_i=±1 for its sign at i. Each coordinate has mean zero by the complementary length symmetry. Put c(h)=E[Y_iY_(i+h)]. For 0≤h≤9 the mismatch fraction is h/10, hence c(h)=1−h/5. At h=10 the mean mismatch fraction is (9/10+1+9/10)/3=14/15, so c(10)=−13/15, and reflect the other values. For two independent words the comparison signs have pair correlation c(h)^2. Consequently the symmetric-difference variance is (20/4) Σ_h c(h)^2 = 1474/45 in word-bit units, or 1474/5 after applying the orbit weight three. The extra marked disjoint corner has bit-distance variance 117920/3600 from the published coefficient table, or 117920/400 = 1474/5 after applying the orbit weight three, exactly as well. Thus these two visually distinct sectors have **the same variance**, despite different distance polynomials.

The base variance adds 2/4 from the two unit bits and 5·9/4 from the five Frobenius-weighted bits. The shared-free twenty-bit register adds 45. The remaining ratio-orbit Bernoulli factors have variance w²/4 at weight w, and their multiplicities are as in the factorized law. Summing those terms gives the four values displayed above. This exact equality of the two sector variances is another reminder that moments alone do not determine their marked distance laws.
