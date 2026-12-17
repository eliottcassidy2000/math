# A rank-four A5 order ledger fits in one optimal quartic scalar

The [general algebraic nonsplit construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d6bcd40f0d3c08bbf84d625056710527e7a6c4c5/research/erh-algebraic-weighted-nonsplit-window-certified-precision.md) takes four independent weights over a cyclotomic field in A5. The actual A5 order lattice needs less: one positive window on **three** classes suffices, with scalar coefficients in the real quartic field Q(√2,√5). Absolute degree four is optimal, and the worst-case bounded-height separation has the sharp exponent −3.

## A quartic encoding with positive prime weights

Use the [A5 normalized nonsplit coefficients](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0f898ecba499ed3607f3533c48b9adfd8fb532a1/research/erh-a5-nonsplit-minimal-zero-bank-and-pooled-grh.md):
```
U2=t−a−b+d,  U3=t+c−d,
V1=P+√5 Q,   V2=P−√5 Q,
P=t+(a+b)/2−c,  Q=(a−b)/2.
```
The integers (t,a,b,c,d) are the five formal Artin orders and t is taken as known. The density-normalized scalar
```
S = U2 + √2 U3 + (√2+√5)V1
  = (U2+5Q) + (U3+P)√2 + P√5 + Q√10
```
determines Q and P from the last two coordinates, then U2 and U3 from the first two. Hence it recovers all orders when t is known, or the quotient by the regular direction without t. The actual weights on primes are 4 on order two, 3√2 on order three, 5(√2+√5) on the named order-five class, zero elsewhere; the rational density divisors are absorbed. The order-five input can use the [oriented norm](https://github.com/eliottcassidy2000/math/blob/a83f4db5680c2605aefb6228da2f9b2b088b3251/research/chebotarev-a5-order-five-class-one-oriented-norm-in-quintic.md) to name the class. A positive nonsplit scalar that reconstructs the ledger is not the same as a positive pool with a fixed strict sign on every formal nonnegative order vector.

With t fixed, the other orders form a rank-four lattice, and the coefficient is linear. An output contained in any number field of absolute degree at most three has a nontrivial rational kernel, and clearing denominators makes an integer collision. Translating sufficiently far into the positive orthant gives such a collision even if the orders must be nonnegative. Thus degree four is optimal in this formal scalar model. The [integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinction is between independent formal class labels and the lower-rank set of ledgers that can actually arise from one virtual character.

## Precision is of order M^-3, and cannot improve in general

Assume all candidate integer orders have absolute value at most M≥1 and fixed t. For two distinct ledgers, 2ΔS is a nonzero algebraic integer. Its four real conjugates have absolute values at most 110M: for one ledger |U2|≤4M, |U3|≤3M, |P|≤3M, |Q|≤M, and any conjugate of 2S is less than 55M in magnitude. The norm is a nonzero integer, so
```
|ΔS| ≥ 1/(2(110M)^3).
```
An exact scalar measured to less than half this radius can be decoded uniquely. Conversely, with t fixed, the nonnegative integer orders 0≤a,b,c,d≤M give (M+1)^4 distinct real scalars in an interval of length O(M). Ordering them forces some gap O(M^-3). This matches the exponent of the lower bound without claiming the constant is optimal.

This is a precision statement about the local analytic coefficient, not the precision with which any finite prime sum estimates it. It inherits the two-sided smoothed-window interpretation of the cited scalar criterion, but neither proves GRH nor says these formal order vectors occur.
