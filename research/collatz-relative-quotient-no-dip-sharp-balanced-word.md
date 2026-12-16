# A comparable Collatz return without a dip has exponentially small relative quotient

2026-12-16. Strengthens [the relative quotient versus initial dip](https://github.com/eliottcassidy2000/math/blob/5bfe4135466fd445ea3ed4ab8cfa5859dd5d9a44/research/collatz-relative-return-quotient-certifies-break-budget.md) by accounting for **every** prefix. On either rail use full steps, with e halvings, o odd moves, and a=e-o+1. Let G be the gcd of the endpoint table orders and C_* the maximum carry at these counts. For a comparable-height segment on a nonrepeating orbit whose minimum height is m and whose start is x_0,
```
G/C_*  <<  2^(-a) [1 + (x_0/m) o].
```
The constants use a fixed comparability band for the endpoint ratio; on a segment without any dip below its start this is O(o 2^(-a)). For comparable endpoints a=(log_2 3-1)o+O(1), so this is exponentially small as the odd count grows. In the other direction, a fraction bounded below forces an exponentially deep valley, not just a small early decrease. The result is necessary for a specified large-gcd return, not a proof there is one on an escaping orbit.

## Convert the carry to reciprocal prefix multipliers

Let E_i be the halvings before the i-th odd move in forward order, i=1,...,o, and P_i=3^(i-1)/2^E_i its bare multiplier at that point. In the positive carry formula of the cited fixed-count calculation, count its summands in forward instead of backward order. The backward variables are j=o-i+1 and s_j=a+i-1-E_i. Substitution gives the exact identity
```
C = 2^e - 3^o + (4/3) 3^o sum_(i=1)^o P_i^(-1).
```
The endpoint gcd equals gcd(M_start,C). Meanwhile C_* = 4*3^o*2^a - 7*2^e - 3^o. With comparable counts, this is comparable to 3^o*2^a, and 2^e/3^o is bounded. The [summable signed table correction](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md) gives P_i comparable to x_i/x_0 uniformly along a nonrepeating orbit, where x_i is actual height before the odd move. Bounding all x_i below by m gives the claimed result. Thus if a fixed positive fraction G/C_* is observed, m/x_0 is O(o 2^(-a)). Using [translated two-ended occupancy](https://github.com/eliottcassidy2000/math/blob/dcc1e65c739970a873ffd22e5fca01d2646d9899/research/collatz-two-ended-return-barriers-sharp-logarithmic-occupancy.md) and dyadic height bands also bounds the reciprocal sum by
```
O(x_0 * m^(theta-1) / log(2m)^(3/2)),
theta=H_2(log_3 2).
```
Take the smaller of the two budgets. These bounds count points of the same injective orbit; there is no independence assumption.

## Sharp finite no-dip order and its extremizer

Set beta=log_2 3 and e=floor(beta o). In the formal full-clock model require all prefix multipliers to be at least one. Necessarily E_i<=floor(beta(i-1)). Since the carry is strictly increasing separately in every E_i, its maximum is attained precisely when all these bounds are reached. This is possible: after odd move i put floor(beta i)-floor(beta(i-1)) halvings, either one or two. At the ends of these macro steps the multiplier is 2^{fractional part of beta i}, strictly between 1 and 2 for all i>=1. Within each macro it never dips below one; the shortcut version also stays below 3, matching [the sharp peak-window construction](https://github.com/eliottcassidy2000/math/blob/35ce422c9d563f5b034463a0383f8d82d8693a30/research/collatz-sharp-threefold-peak-threshold-for-no-descent-segments.md).

Thus at equal counts the exact maximum uses sum_(i=0)^(o-1) 2^(-{beta i}) in the carry identity. Irrational rotation gives its average limit 1/(2 log 2), so the normalized optimum is asymptotic to
```
o / (6 log(2) 2^a).
```
These are actual quotient examples, not only carries: the maximal no-dip word has odd carry C, so require the starting table divisible by C and lift together with the exact dyadic word via CRT. Sufficiently large positive representatives make every nonempty actual prefix stay above its start on either rail, since all the finitely many bare inequalities are strict. Endpoints are comparable. This is sharp in order for the no-dip bound; no claim that a fixed seed realizes this family at arbitrarily long horizons.
