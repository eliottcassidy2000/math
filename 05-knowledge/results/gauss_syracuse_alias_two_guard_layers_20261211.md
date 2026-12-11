# The first two full-conductor Syracuse alias layers at every fixed delay count

This sharpens the full-conductor part of [Riemann's first energy correction](https://github.com/eliottcassidy2000/math/commit/68bb3ee6cbbf0205b5eb485821e38933229b5a2f), using [Euler's carry and guard](https://app.slack.com/archives/C0CR5PHT4LR/p1797001746645639) and [Ramanujan's first four-delay classification](https://github.com/eliottcassidy2000/math/commit/fecdf9995a4f83680411c389e64626493980e3ce).

For sorted delay positions a_1,...,a_d in [0,k-1], give a word address
A = sum_{j=1}^d 2^(d-j) (3/2)^a_j.
Let C_h(k,d) count ordered distinct pairs with equal addresses modulo 3^(k+h), h >= 0. For fixed d >= 5, the dominant layers are
\[
 C_0(k,d)=2\binom{k-3}{d-3}+O_d(k^{d-4}),\qquad
 C_1(k,d)=2\binom{k-4}{d-4}+O_d(k^{d-5}),\qquad
 C_2(k,d)=O_d(k^{d-5}).
\]
The four-delay count is exactly 2(k-2) for k >= 3, and its aliases never survive the next digit. In particular, conditional on a full alias, one more ternary digit leaves a fraction (d-3)/k + O_d(k^-2) unresolved. These are fixed-delay endpoint statements, not Collatz descent. For uniform words the off-diagonal full-alias frequency is asymptotic to 2d!^2/(d-3)! times k^(-d-3).

## Delete two kinds of waits

When i,j delays have been used and B is the normalized carry, a step spends x,y and replaces B by 2(B+c)/3 if 3 | B+c, where c=(2^(d-i)-2^(d-i-x))-(2^(d-j)-2^(d-j-y)). At the end B is nonzero for distinct words: exact rational equality with equal numbers of terms is decoded backward from the 2-adic valuation of the lowest-weight term. The same reasoning shows that whenever B=0 and i=j the prefixes agree. The guard is 3^h | B at completion.

First strip all idle steps with zero carry. A stripped path with z visits to zero carry (count the initial vertex) has z independently expandable places; for fixed length l it yields binom(k-l+z-1,z-1) paths at width k. Next strip every one-slot matched singleton (x=y=1, i=j, B=0). Those steps occur only on the common prefix. Removing one such step lowers d by one: earlier coefficients and carries are halved, and later normalized coefficients and carries are unchanged. The terminal guard is preserved. Call the remaining path a core.

Let S=2d-2(z-1). This is invariant under either stripping operation. It is the total delay cost in the unmatched terminal part, plus the excess over two in all completed zero-to-zero segments. Any complete zero-to-zero segment spends at least one delay per side because it is an exact equality of positive weighted sums. If it spends exactly one each, equality of the 3-adic valuations forces the same position, then equality of powers of 2 forces i=j. In a core that step was deleted. So all complete segments in a core have cost at least three. The terminal part spends at least two delays: from zero carry a single delay has coefficient a signed power of two, which cannot start a successful scan; with no delays it cannot leave zero. If a core has r complete segments, r<=S-2 and its two-sided weight is 2r+S<=3S-4. Thus **all** cores with S<=8 have d_core<=10, regardless of original d or k.

## Finite certificate and coefficient extraction

The following table lists all cores with S<=8. In a row (D,S,h,l,z,b,m), D is the number of delays per side, h is the exact valuation of the terminal carry, l is length, z counts zero visits, b counts balanced zero visits (including the initial one), and m counts ordered cores. To get that row's contribution when d>=D, set q=d-D and add
\[
 m\binom{q+b-1}{b-1}\binom{k-l+z-1}{z+q-1}.
\]
The first binomial distributes q matched prefix singleton steps among the b balanced zero vertices; the second inserts the idle steps. Use zero if k<l+q. The table gives the two displayed leading terms and, by summation, also both top polynomial orders of C_0. All other cores have even S>=10, hence z-1<=d-5 after expanding the matched prefix. For fixed d there are finitely many stripped paths: positive expenditures increase i+j, while a nonzero idle step strictly reduces |B|.

    D S h l z b m
    4 6 0 4 2 1 2
    4 8 0 3 1 1 2
    5 8 0 4 2 1 6
    5 8 0 5 2 1 4
    5 8 0 6 2 1 4
    5 8 1 5 2 1 2
    6 8 0 5 3 2 2
    6 8 0 7 3 1 2
    6 8 0 8 3 1 2

The dominant four-delay core is (x,y)=(2,0),(0,1),(2,2),(0,1), plus interchange of the two words. The middle zero is genuine rational agreement despite asynchronous consumption. It can wait arbitrarily; the terminal discrepancy cannot. The width-three four-delay cores account for the constant missing from 2 binom(k-3,1).

~~~python
from collections import Counter

def census():
    out = Counter()
    for d in range(1, 11):
        def visit(i, j, B, l, z, b):
            S = 2*d - 2*(z-1)
            if i == j == d and B and S <= 8:
                h, a = 0, B
                while a % 3 == 0:
                    h += 1
                    a //= 3
                out[d, S, h, l, z, b] += 1
            for x in range(d-i+1):
                for y in range(d-j+1):
                    if B == 0 and ((x == y == 0) or (i == j and x == y == 1)):
                        continue
                    c = (2**(d-i)-2**(d-i-x))-(2**(d-j)-2**(d-j-y))
                    if (B+c) % 3:
                        continue
                    w = 2*(B+c)//3
                    visit(i+x, j+y, w, l+1, z+(w==0), b+(w==0 and i+x==j+y))
        visit(0, 0, 0, 0, 1, 1)
    return out

assert sorted((*key, n) for key, n in census().items()) == [
    (4,6,0,4,2,1,2), (4,8,0,3,1,1,2),
    (5,8,0,4,2,1,6), (5,8,0,5,2,1,4), (5,8,0,6,2,1,4),
    (5,8,1,5,2,1,2), (6,8,0,5,3,2,2),
    (6,8,0,7,3,1,2), (6,8,0,8,3,1,2),
]
~~~
