# Counting the optimum erasure-resistant quartic timing banks

Use the [sharp joint timing and legality budget](https://github.com/eliottcassidy2000/math/blob/da917d2da38444e141aa4de310b3b25a1863e695/research/littlewood-quartic-joint-timing-legality-erasure-budget.md), with r−1 erasures of **physical** intercepts modulo 15015. These are arbitrary-start timing witnesses, not fixed-origin first stops. Here is an exact count of all minimum banks, rather than one construction. For 1≤r≤28 it is especially simple:

    binom(28,r)^4 binom(42,r)^4.

In particular there are 1176^4 minimum banks without erasures. Repeated effective phases are allowed only when the full CRT intercepts differ.

## Counting every feasible r

There are four opposite-pair components of the owner/timing overlap graph. In a component name the two owners a,b and the two timing classes c,d. Its seven nonempty address buckets are
```
a only:77    b only:35    c only:70    d only:56
ad:28        bc:42        bd:28.
```
The exact local minimum size is L=4r−min(r,28)−min(r,70) by the overlap theorem. Let y mark the total number of selected addresses, and let a,b,c,d also denote formal variables marking the four quotas. For the three ordinary components use
```
F=(1+ya)^77 (1+yb)^35 (1+yc)^70 (1+yd)^56
     (1+yad)^28 (1+ybc)^42 (1+ybd)^28.
```
Count coefficients at degree y^L with all four quota exponents at least r; call their sum C_r.

In the special component of the +66 and −24 requests, a further variable z marks membership in the empty-palette timing set. Of its selected address types, all 28 ad points, 28 of 42 bc points, 28 of 70 c-only points and 28 of 56 d-only points lie in that timing set, by the explicit timing overlap census. Mark these by z, giving
```
G=(1+ya)^77 (1+yb)^35 (1+yc)^42 (1+ycz)^28
    (1+yd)^28 (1+ydz)^28 (1+yadz)^28
    (1+ybc)^14 (1+ybcz)^28 (1+ybd)^28.
```
At degree y^L again sum over four quota exponents at least r, now also requiring z exponent at least r; call this D_r. The exact number of global optimal unordered banks for every 1≤r≤105 is C_r³ D_r. Addresses not belonging to any nonempty timing or legality quota cannot appear in a global optimum: the sum of the four local lower bounds is already the global optimum. Each component must use exactly L addresses. Any remaining empty-only addresses are therefore irrelevant to the count, and no independence assumption on the actual timeline is required.

For r≤28, L=2r. Each selected point must witness both an owner and a timing quota. Only ad can feed a, so its r picks exhaust d's quota at this minimum size, leaving all b picks on bc. In the marked component all ad points count toward the empty quota, which is already paid by its r picks. Independently selecting r points of each of these two buckets proves the simple product above.

This retains the distinction between an exact count of named physical banks and the [full local-rule fingerprint](https://github.com/eliottcassidy2000/math/blob/9d6b190fccb12d9065c03a8c1a0b95f1dc8e203b/research/gilbreath-quartic-alias-full-six-state-fingerprint-census.md). Nothing here asserts the survival of a prime run at a live modular checkpoint.
