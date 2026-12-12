# Discrete-distance improvements to both Fibonacci-wing strength-four budgets

The [shortened Kerdock construction](https://github.com/eliottcassidy2000/math/commit/f4f9da994edb7de3412f05ee96fc5fb8ab25314f) gives a strength-four binary mask bank on either wing with 2,048 rows. For this strength-four class we can improve the lower bounds to **1,600 at 55 contacts** and **640 at 34 contacts**. These are lower bounds only, and do not assert that arbitrary Hamilton cross-moment readers must have strength four.

Let x_i be any fixed mask in the bank and A range over its N rows, counted with multiplicity. On writing z=<x_i,A> in ±1 coordinates, agreement with uniform independent signs on every four distinct coordinates forces
E z=E z³=0, E z²=n, E z⁴=3n²−2n.
Every z lies in {−n,−n+2,...,n}. If Q is any quartic nonnegative on that grid, the self-match z=n is one term in the nonnegative sum, hence N E Q(z)≥Q(n). Unlike a globally nonnegative square, a degree-four polynomial can be negative between consecutive available distances.

- n=55: take Q(z)=(z+9)(z+7)(z−5)(z−7). Each parenthesized pair of consecutive grid roots gives a nonnegative product on the odd grid. E Q=6,000 and Q(55)=9,523,200. Thus N≥1,587.2, rounded up to 1,600 by the mandatory multiple of 16. The Rao dimension bound, rounded in the same way, is 1,552.
- n=34: take Q(z)=(z+8)(z+6)(z−4)(z−6). E Q=2,240 and Q(34)=1,411,200. Thus N≥630 and rounding gives 640, rather than the rounded Rao value 608.

If N=1,600 on 55 contacts, each row has only 76,800 total off-diagonal Q cost, enough for at most 80 rows outside the four correlation levels −9,−7,5,7 (each nonzero off-level Q is at least 960). Every pair then has correlation between −19 and 17, so there are no duplicate or opposite rows. Similarly at N=640 on 34 contacts, each row has at most 35 peers outside −8,−6,4,6. Near the candidate minima, searching an arbitrary binary matrix ignores this near-four-distance condition.

**Physical complement costs more.** If the bank is an equal-weight union of opposite pairs, quotient by them. All even moments of z remain fair. Use Q=(z²−a²)(z²−(a+2)²), nonnegative on the parity grid, and count the self-pair once: (N/2) E Q≥Q(n), where N now counts the physical masks. At n=55 take a=7: E Q=5,784 and Q(55)=8,761,344, giving N≥3,029.51 and hence 3,040. At n=34 take a=4: E Q=2,208 and Q(34)=1,276,800, giving N≥1,156.52 and hence 1,168. These are specifically strength-four bounds for respecting the physical complement involution, not statements about first-moment readers.
