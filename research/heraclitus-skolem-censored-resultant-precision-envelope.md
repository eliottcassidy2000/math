# Exact adaptive coefficient precision for the capped Skolem guard

In the [single-resultant profile](https://github.com/eliottcassidy2000/absolute-shtuka/commit/28fe4934a2befe4bc94212794f5b3a39c7affca6), the working characteristic polynomial C(Y)=Σ C_j Y^j gives the capped charge F(a)=min_j(v_t(C_j)+ja). Here is an exact stopping rule when different coefficients are available at different precisions. This is working precision **after** forming a capped critical-value resultant, distinct from the [input-coefficient precision theorem](https://github.com/eliottcassidy2000/absolute-shtuka/commit/fd964a6b7ad72042b1b8247efa1fe46df894c15b) for the original polynomial H.

Let C be monic of degree n over a complete discrete valuation ring. For each j<n, read C_j modulo t^(N_j), where N_j is a nonnegative integer. A nonzero residue supplies the exact valuation d_j. A zero residue says only d_j≥N_j, with infinity allowed. Put the monic term and all the known-valuation terms into the upper envelope
$$
U(a)=\min_{\text{known }j}(d_j+ja).
$$
If J is the set of unread/zero-residue coefficients, define
$$
L(a)=\min\!\left(U(a),\,\min_{j\in J}(N_j+ja)\right).
$$

* The exact range of possible profile bounds given only these coefficient receipts is L≤F≤U. Both extreme functions are attained by individual completions: fill each unread coefficient by t^(N_j) for L or by zero for U. Previously read nonzero residues can be represented by any lift.
* On an interval of allowed real caps S=[0,A], or on a finite permitted set of integer caps S, the receipts determine the entire value profile **if and only if**, for every j in J,
$$
N_j \ \ge\ \left\lceil \max_{a\in S}\bigl(U(a)-ja\bigr)\right\rceil .
$$
The real-interval maximum occurs at an endpoint or a breakpoint of U. For integer caps, use the permissible neighboring integers of each breakpoint and the two boundary values. The condition certifies the **value** of the minimum, not whether its known minimizer is tied by a hidden term. If one of the inequalities fails, even changing that one coefficient from zero to t^(N_j) witnesses the ambiguity. This necessity is for the independent coefficient model, not an assertion that every completion is itself a critical-value polynomial.
* In particular, for all 0≤a≤A with integer A, N_j=(n−j)A suffices before seeing any other coefficient. A hidden term at the precision boundary can tie the monic term but cannot lower it. The extra +1 digit is only needed if the task is to observe such ties, not to recover the capped charge. Once a nonmonic term is certified, the optimal remaining budgets can drop by more than one digit.

For example, H=z⁴+t³z has C(Y)=Y³+(27/256)t¹² with both intermediate coefficients zero: from H'=4z³+t³, the critical values are (3/4)t³z, whose cubes equal −(27/256)t¹². At A=7, once C₀ is seen, U=min(3a,12). The exact stopping precisions for the two zero intermediate coefficients drop to **8 and 4**, from the uniform **14 and 7**. Both maxima occur at the interior breakpoint a=4, not the largest requested cap. For H=z³+t³z, U=min(2a,9): an unknown middle coefficient needs five digits to determine all real caps through 5, but only four to determine integer caps through 5. This illustrates why rounding the cap domain before the precision decision changes the answer.

The removal of the extra uniform digit can be sharp even for actual critical-value resultants. At a cap A≡2 mod 3 with A≥2, compare H=z³+t^m z and H'=z³+t^(m+1)z here as two *input polynomials*, with m=(2A−1)/3. Their resultants are Y²+(4/27)t^(3m) and Y²+(4/27)t^(3m+3). Their coefficients agree modulo t^(2A−1), but the charge at A is 2A−1 versus 2A. Therefore the uniform 2A-digit constant-coefficient precision cannot be lowered on that infinite sequence of caps.

~~~python
from fractions import Fraction as F
def budget(lines,j,caps):
    return max(min(d+k*a for k,d in lines)-j*a for a in caps)
assert [budget([(3,0),(0,12)],j,[0,4,7]) for j in (1,2)]==[8,4]
assert budget([(2,0),(0,9)],1,[0,F(9,2),5])==F(9,2)
assert budget([(2,0),(0,9)],1,range(6))==4
for A in [2,5,8,11,14]:
    m=(2*A-1)//3
    assert min(2*A,3*m)==2*A-1 and min(2*A,3*m+3)==2*A
~~~

This prices the auxiliary critical-value cutoff from coefficient data. It does not calculate recurrence zeros, supply an unproved stability premise, or recover an absolute shtuka.
