# Near-total low-height Type II labels force a large ambient integer

Fix m≥4 and integers K,H≥1, U≥0. Suppose all but U rows Y≤K admit a reduced label u/v, height max(|u|,v)≤H, satisfying vp≡u mod mY−1 for one integer p. Labels need not come from a fixed finite menu. If |p|>H, then
```
K < (2H²+m)(U+1) [m log_m(H(|p|+1)) + m + 1].
```
In particular for polynomial-size p (with exponent fixed) and H≤|p|, one needs (U+1)(H²+1) ≫ log(K)⁻¹ K, with constant depending on m and the polynomial exponent. Conversely, with H fixed and U bounded, admitting the labels forces |p| exponential in K. This is a condition on the chart assignment, not on whether an Erdős–Straus decomposition exists.

The [square-root rigidity proof](https://github.com/eliottcassidy2000/math/blob/adacb957b518acfc7c98723fbf71e2338efe3212/research/erdos_straus_rational_labels_sharp_square_root_rigidity_20261214.md) transports a common chart from a large shared divisor. Here keep the actual integer defect of that chart instead of using only its label equality.

Let q be the least integer congruent to 1 modulo m and greater than 2H², so q≤2H²+m, and let A=floor(K/(q(U+1))). If A=0 the stated bound is immediate. Every labeled row with q|mY−1 uses the same fraction u*/v*: the cross determinant of any two labels is a multiple of q of absolute value at most 2H². There is at least one such labeled row. For every a≤A with (a,m)=1, the rows with lcm(q,a)|mY−1 form one class modulo lcm(q,a), hence number at least floor(K/(qa))≥U+1. At least one of them is labeled, by the very same u*/v*. Consequently the nonzero integer defect v*p−u* is divisible by the lcm of all a≤A coprime to m.

Among those cofactors lie 1,1+m,…,1+Jm, J=floor((A−1)/m). Their lcm is at least their product divided by J!, hence at least m^J. Prime by prime, choose a term of maximal valuation; all other valuations are bounded by those of the differences from that term, since the differences are m times index differences and every prime of a term is coprime to m. The product of those differences in the indices divides J!. Therefore
```
m^J ≤ |v*p−u*| ≤ H(|p|+1).
```
Now A≤mJ+m and K<q(U+1)(A+1), giving the displayed bound. No primality, density theorem or inverse assumption on v* is needed. The same proof gives the stronger exact lcm obstruction if that number is computed rather than lower-bounded.

This adds an ambient-height axis to the chart threshold: for p of polynomial height and polylogarithmically many holes, sufficiently low labels do not merely agree on almost all rows; such an assignment cannot exist at all unless the integer p itself fits in the allowed chart. Arbitrarily large primes in the known square-root counterexample are therefore not an incidental choice.
