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

## Closing the one-wrong-reply adaptive gap

For any e, h flagged erasures cost **exactly h additional adaptive reads** in this fresh-time model: erase the first h for the lower bound; for the upper bound implement the no-erasure strategy, replacing each flagged read by a fresh time with the same normalized row modulo the read precision. Thus, for any e, the clean-erasure argument above already gives 2e+h+2 whenever L≥2e+2, rather than requiring L≥2e+h+2.

For one wrong reply the complete adaptive budget is **h+5 when L=2 or 3, and h+4 when L≥4**. Only L=3 needs a new argument. This means p=3 and a=0. Restrict the coefficients to
```
(A,B)=(3^(t+D−1)c−3^(t−1)b, 3^(t−1)b),   b,c in {0,1,2}.
```
The normalized read at time n is then 3^(t+D−1) times c+ηbn mod 3, with η=(q−1)/3^D mod 3 nonzero. Different slopes give different targets. Thus the finite field adversary below lifts exactly to *full physical replies*, not only to a reduced surrogate.

By erasing first, reduce to h=0. Return zeros to the first two reads. If the third visits a new class completing all three, give it a nonzero value. The reported values are noncollinear. For the fourth read, give the previously reported value at that class: two of the three pairwise interpolating lines pass through that point, each has spent at most one lie, and their slopes are distinct. Otherwise give another zero at the third read. The first three replies then occupy only one class or two classes with counts 2 and 1. In the two-class case, take any nonzero slope line vanishing on the class with two reads, and answer its value on the fourth read. It has one prior mismatch, and the zero target has at most one new mismatch. In the one-class case use the same argument with a line vanishing at the sole class, so there are no prior mismatches. This proves that four reads cannot suffice. Five are enough by using the two-class sequential certification strategy on any two distinct classes: it does not need to use the third one.

For example, at L=3 with one wrong plus three erased replies, the adaptive budget is eight, versus nine fixed. This is an exact two-root lift of a small affine adversary, not an adaptive upper bound for a general rectangular cluster.
