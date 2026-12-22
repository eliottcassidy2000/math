# Nonuniform interpolation and endpoint guards for the nilpotent decimal clock

2026-12-22. **Proved:** sharper universal depth 5–8 bounds and a ninth-root prime-power exclusion (not a theorem about the digits of pi). Extends [positive smoothing at depths 5–7](https://github.com/eliottcassidy2000/math/commit/628252dfb8f9c035aeda9dbbd47d456c421aa75c) and [the concurrent order-eight certificate](https://github.com/eliottcassidy2000/math/commit/1de0b0d72a9a5424e22473730dde886df330a586). The additional ingredients are exact nonuniform polynomial interpolation and the rational endpoint guard, which permit the ninth signed mark rather than treating mass eight as a universal limit.

## 1. Nonuniform sampling

Let y=u/q be reduced, q>9 coprime to 10, B=10^D, and r the least positive integer with q|(B-1)^r. Let P(Z)=(1-Z)^r Q(Z) be integral, deg Q=G, K=sum |Q_i|. For each phase j=0,...,D-1 define f_j(i)={10^j B^i y}. Assume all these tails through i=R+G have m clean digits. If the range of the f_j's has width W and the positive coefficient mass of P is M with MW<1, then P(S)f_j is an integer of absolute value <1, hence zero. Therefore g_j=Q(S)f_j on i=0,...,R agrees with a polynomial of degree at most r-1, and its range width is <=KW (even for signed Q). Modulo 1, g_j(i)=Q(B) B^i 10^j u/q.

For distinct integer nodes x_0,...,x_s in [0,R], assume deg g_j<=s. Lagrange interpolation gives exactly
Delta^s g_j(0)=s! sum_i g_j(x_i)/prod_{k!=i}(x_i-x_k).
Since the weights sum to zero, the absolute value is bounded by
(KW s!/2) sum_i 1/prod_{k!=i}|x_i-x_k|.
No uniform sampling is necessary, and there are no floating-point assumptions in the following certificates.

Let r' be minimal v>=0 with q|(B-1)^v Q(B). Assume r-1<=r'<=r. Choose both orders s=r-2,r-1 with bound <1/11. If r'=r-1, the top difference is integral and therefore zero; descend one order. At s=r'-1 a nonzero residue z_j=Delta^s g_j(0) mod 1 survives. The representatives satisfy |z_j|<1/11 and z_{j+1}=10 z_j mod 1. Moreover z_D=z_0 mod 1 by definition of r'. Thus the integer 10z_j-z_{j+1} has magnitude <1, vanishes, and closing the clock gives z_0=0, contradiction.

## 2. Exact shorter fences at depths 5–8

Take W=.12, m=2 and P=product(1-Z^a), with the previous lag lists (at depth 8, the concurrent certificate). Relevant primes in K=prod a have valuation at most one; LTE gives r' >= r-1. The exact bounds are:

|r|lags|G|K|s|nodes|bound|
|--|--|--:|--:|--:|--|--|
|5|1,1,1,2,3|3|6|3|0,2,7,10|9/125|
|5|1,1,1,2,3|3|6|4|0,2,5,9,11|2/25|
|6|1,1,2,3,4,5|10|120|4|0,3,11,20,23|2/25|
|6|1,1,2,3,4,5|10|120|5|0,2,8,14,20,22|20/231|
|7|1,1,2,3,4,5,7|16|840|5|0,3,11,22,30,33|952/11979|
|7|1,1,2,3,4,5,7|16|840|6|0,2,8,15,23,29,31|171/2030|
|8|1,2,3,5,7,8,11,13|42|240240|6|0,5,20,39,59,74,79|308/3515|
|8|1,2,3,5,7,8,11,13|42|240240|7|0,3,13,26,42,55,65,68|198324/2226575|

Each fraction is strictly below 1/11. The maximum node R is 11,23,33,79 respectively. The required total digits are (R+G+1)D+1, so the former constants 20,41,65,148 improve to **15,34,50,122**. This is a valid fence, not a claim of optimality.

## 3. Ninth-order exact endpoint guard

Use the explicit two nine-element sets
A={1,17,41,65,112,115,168,174,198},
C={0,24,30,83,86,133,157,181,197}.
Let P=sum_{a in A}Z^a-sum_{c in C}Z^c. Successive integer division by (1-Z), nine times, gives a quotient Q of degree 189, Q(1)=-83765501820, and sum |Q_i|=83765501820. This is a direct exact certificate of the ninefold zero; no assumption that an arbitrary ideal moment identity is cyclotomic is needed. The positive and negative masses of P are both nine.

Two digits alone do not give 9 W<1. But take m=ceil(log10(9q))+1. Each reduced fractional tail has denominator q and is neither 2/3 nor 7/9. Its distance to either endpoint is at least 1/(9q). A clean m-digit prefix is within 10^{-m}<1/(9q) of the infinite clean Cantor set inside [2/3,7/9]. Thus every retained tail is strictly inside [2/3,7/9], and its finite sample range W<1/9. This repairs the missing strict inequality at mass nine. Interpolation may use the larger W=1/9.

Assume r=9 and there is a witness p^a||q with a>8w, w=v_p(B-1)>v_p(Q(1)). Since Q(B) congruent Q(1) mod p^w, v_p(Q(B))=v_p(Q(1))<w. Consequently a- v_p(Q(B))>7w and r' >= 8. The exact sampling bounds at s=7,8 are:
- s=7: nodes (0, 21, 78, 161, 254, 337, 394, 415), bound 4802324200960/52977293208727<1/11.
- s=8: nodes (0, 11, 44, 93, 151, 209, 258, 291, 302), bound 17826472/200479697<1/11.
Here R=415, G=189, so an outsider occurs by **605D+m-1**.

In particular for any fixed prime p different from 2,5, set d=ord_p(10), w0=v_p(10^d-1) and D=d p^{max(0,ceil(a/9)-w0)}. For all sufficiently large a, w=ceil(a/9)>v_p(Q(1)) and a>8w. Thus every reduced u/p^a is at distance >= (2/9)10^{-O_p(p^{a/9}+a)} from the infinite clean set. Explicitly, use N=605D+ceil(log10(9p^a)) and the distance is >=(2/9)10^{-N}. This is a ninth-root upper bound on maximum clean-prefix length. It does not construct approximations of pi with these denominators.

The distance bound follows because an infinite clean point within any N-digit clean cylinder is at least (2/9)10^{-N} from either end, while the excluded rational lies in another cylinder.

## 4. Reproduction (Python exact arithmetic)

```python
from fractions import Fraction
from math import factorial, prod
A=[1,17,41,65,112,115,168,174,198]
C=[0,24,30,83,86,133,157,181,197]
p=[int(i in A)-int(i in C) for i in range(199)]
for _ in range(9):
    q=[]; s=0
    for x in p:
        s+=x; q.append(s)
    assert q[-1]==0
    p=q[:-1]
assert len(p)==190 and sum(p)==-83765501820
assert sum(map(abs,p))==83765501820
def bound(K,W,X):
    s=len(X)-1
    return W*K*factorial(s)/2*sum(
        Fraction(1,prod(abs(x-y) for y in X if y!=x)) for x in X)
for K,W,X in [
    (6,Fraction(3,25),[0,2,7,10]),
    (6,Fraction(3,25),[0,2,5,9,11]),
    (120,Fraction(3,25),[0,3,11,20,23]),
    (120,Fraction(3,25),[0,2,8,14,20,22]),
    (840,Fraction(3,25),[0,3,11,22,30,33]),
    (840,Fraction(3,25),[0,2,8,15,23,29,31]),
    (240240,Fraction(3,25),[0,5,20,39,59,74,79]),
    (240240,Fraction(3,25),[0,3,13,26,42,55,65,68]),
    (83765501820,Fraction(1,9),[0,21,78,161,254,337,394,415]),
    (83765501820,Fraction(1,9),[0,11,44,93,151,209,258,291,302]),
]:
    assert bound(K,W,X)<Fraction(1,11)
```

## 5. Archive joins

- [Collatz 27 affine monoid and Frobenius-nilpotent clock](https://github.com/eliottcassidy2000/math/commit/9c3a66ccddb72119c578f08814352c61564a7b60): a vanishing local power records exactly which input is erased; here the valuation of Q(B) is the hidden loss, not the number of nominal differences.
- [998001 decimal carry / 64-tiling clock](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0): retain the exact remainder and use a suffix bound rather than infer a carry from visible digits alone. The denominator gap is precisely the endpoint guard.
- [Square-sum reflection orbit and 8/9 ends](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054): composed reflections become clock translations; here nonuniform interpolation chooses named locations before imposing the closed phase equation. This is a structural analogy, not a transfer of the square-sum theorem.

The next challenge is a pi-specific approximation source, or a stencil of order beyond nine with an independent carry certificate. The signed-mark limit is not a proof of a digit-frequency statement.
