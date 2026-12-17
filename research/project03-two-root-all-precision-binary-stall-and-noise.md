# Two-root sampling: exact precision classes and a dyadic stall

Let x≠y be units of Z_p with x≡y mod p. A sample at a distinct nonnegative integer time n is A x^n+B y^n mod p^(t+D+a), where t≥1 is the target precision, D=v_p(x−y) is the clean loss, and a≥0 is the extra precision. Define L by
```
p odd, or p=2 and D≥2:       L=p^(a+1).
p=2 and D=1:               L=2^max(1,a−B0+2), B0=v_2(x+y).
                           If x+y=0, L=2 at every precision.
```
Then **exactly two different time classes mod L** are necessary and sufficient for clean recovery. For a fixed bank of n distinct times the effective minimum distance is n minus the largest class count. Thus for e wrong replies and h flagged erasures the sharp fixed budget is
```
d + ceil(d/(L−1)),   d=2e+h+1.
```
This complements the [prime-power cluster result at clean precision](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9743eb7a5acced416acb9359eec4fcf4a0316305/sources/project03-prime-power-root-clusters-fixed-and-adaptive-fault-budgets.md) and the [universal three-root extra-bit law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/20a12afd381963283f2f9c56271a9127f161a22b/sources/project03-binary-three-root-all-extra-precision-time-classes.md). The stall here is for a *specified* two-root list: even extra bits do not necessarily buy a new time class. The model does not change the Lean hypotheses.

## Exact classes and fixed distance

Write q=y/x. Normalize samples by dividing by x^n, so the row is (1,q^n). For a nonzero time difference m, the determinant valuation is v_p(1−q^m). For odd p, or p=2 and D≥2, this equals D+v_p(m): expand each prime-th power of a principal unit and iterate. If p=2 and D=1, odd m gives 1. An even m gives B0+v_2(m) by first squaring, which has valuation 1+B0, and then iterating the principal-unit rule. For q=−1 even differences give zero determinants. These formulas say exactly that a pair with loss ≤D+a lies in two different classes mod L. Inverting that pair loses at most D+a digits.

For the matching lower bound, take n0 in a largest class. The coefficient change p^(t−1)(−q^n0,1) is nonzero mod p^t, and its reported difference vanishes exactly in that time class, by the same valuation formula. Thus it differs at only n minus the largest class count, while agreement on any two classes forces no target difference. Balancing the class counts attains n−ceil(n/L). Its inversion gives the stated budget.

## Two exact adaptive regimes

When L≥d+1, the fixed and adaptive budgets coincide at d+1. To see the lower bound, erase the first h replies, answer zero on the next time n0, and choose the nonzero change just used. For the next 2e reads, reply zero on the first e and with the change's value on the last e, regardless of subsequent choices of times. The two targets are then both consistent with at most e lies. Hence at least one more sample is required. The fixed bank meets the bound in this regime.

When L=2 the sharp adaptive budget is 3e+h+2 (even if a>0). The same class-supported change serves as the [last-class adversary](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9743eb7a5acced416acb9359eec4fcf4a0316305/sources/project03-prime-power-root-clusters-fixed-and-adaptive-fault-budgets.md). After h erasures, answer zero until the query that first raises both class counts above e; then give the class-supported change on the next e visits to that last class. Both targets are still possible, so a further visit is necessary. For the upper bound, repeatedly sample the same normalized row at different times congruent modulo the order of q at read precision. Certify its true value by e+1 matches, then subtract the mismatches from the lie allowance and certify a row from the other class. There are at most e lies and at most 2(e+1) truthful replies. The lower-bound argument at e=0 is simply the need for two classes.

For example, x=3 and y=5 have D=1 and B0=3. With one lie and no erasures, a=0,1,2 all require six fixed reads or five adaptive. With a=3 there are four classes and four reads suffice even without feedback. In the opposite-sign limit x=−y, the budget stays at the two-class value forever. The intermediate adaptive regime 2<L<d+1 is not settled here.

Direct determinant replay checked 67,200 combinations of time pairs on seven root profiles, including p=2 in both valuation regimes and x=−y, and p=3,5, each at six levels of extra precision.
