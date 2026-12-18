# The first two-row counting-clock collapse is 2 by 4

Continue [Euler's exact two-by-two clock](https://github.com/eliottcassidy2000/math/blob/2002c8c5956c711bd9cd2b1bcc7e24669c094abd/research/unit-imbalance-two-by-two-exact-clock-no-collapse.md) and the [unit-imbalance atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/23bc6755a9f0c1f0f11679d509c7d8f7d9862874/abstract-concepts/unbalanced-path-counting-clock-three-quarter-exponent.md). This is a marked margin count. There are two positive components and n negative ones; the global balanced-shore optimization problem is separate.

Write q_j=a_1+b_j>0 and d=a_2-a_1. For d>0 the exact matching-inventory count has generating series

```
F(z)=[∏(1−z^q_j)^−1 − z^d∏(1−z^(q_j+d))^−1]/(1−z^d).
```

Indeed, after fixing negative inventories y_j with sum Y, the second positive inventory runs through 0,...,Y. Its weight is z^(d i), and the rest of the weight is z^(Σq_j y_j). This is a sum over margins, not over matching tables.

**No collapse for n≤3.** Let ζ be any candidate root of unity (its order divides some pair level). If ζ^d=1, the two products have the same resonant columns and their leading coefficients cannot be equal: the common nonresonant product is the same, while each resonant integer q_j increases to q_j+d. In fact the pole order is one more than the number of resonant columns. If ζ^d≠1, the resonant columns of the two rows are disjoint; unequal counts cannot cancel. Equal nonzero counts require one in each row when n≤3. After canceling identical constants, the leading coefficients would agree only if q+ = −q− (for two columns), or q+(1−ζ^(r+d)) = −q−(1−ζ^r) with a third, nonresonant column of level r. Here q+ and q− are the positive resonant exponents. The latter is impossible by strict positivity of the real parts of the two factors; the former contradicts positivity of q+,q−. When d=0 instead, F=(1+Σ z^q_j/(1−z^q_j))∏(1−z^q_j)^−1. At a candidate root the parenthesis has a simple pole with a nonzero leading coefficient of the same sign at all resonant positions in radial coordinate (1−z/ζ).

**Collapse at n=4.** Take a=(1,3), b=(3,1,2,2), so q=(4,2,3,3) and q+d=(6,4,5,5). The ray lcm is 60. At z=i only the two factors of exponent 4 could contribute, both simple. But the remaining factors of the first denominator are 2(1+i)^2=4i and those of the second are 2(1−i)^2=−4i; z^d=−1. The two leading coefficients cancel. The same happens at −i. No larger candidate order divisible by 4 exists. The poles at orders 2,3,5 remain: at order 2 the equal-phase rule applies, at order 3 the first row has two resonances versus one, and at order 5 the second row has two versus zero. Thus the exact least quasiperiod is **30**, by partial fractions at the surviving roots of unity. All six individual component weights can occur on alternating paths using the atlas shore convention; the marked slice does not require the two total shores to have equal cardinality. Adding a free level-one factor does not affect any nontrivial pole.

**Interpretation.** The pole support of an inventory clock is not the union of its candidate ray frequencies. 2×3 is still rigid, but the second nonresonant factor at 2×4 permits a complex phase to reverse the real-part test. This is an exact counting-period effect, not an improvement of the general upper bound and not a claim about cost periods.
