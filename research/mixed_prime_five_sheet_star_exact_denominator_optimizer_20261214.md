# The full-denominator center for every five-sheet singleton star

Consider p<q<r<s<t and set A=p+q. For the same-sign singleton-shift star the optimal integer center for reduced denominator 16 is exactly as follows. The last column is the increase above the unconstrained minimum in numerator units over 16.

| Condition | Unconstrained median interval | Eligible minimizing centers | Increase |
|---|---|---|---|
| r≥A and p odd | [A,r] | every integer in [A,r] | 0 |
| r≥A and p=2 | [A,r] | A−1 only | 3 |
| r<A<s | {A} | A only | 0 |
| s<A | [s,A] | s−1 only | 1 |

These cases exhaust prime banks: if p=2 then r≥q+2=A because q and r are odd; otherwise A is even and neither r nor s can equal it. In particular {7,11,13,17,19} optimizes at center 16 with cost 969H/16; the unconstrained interval [17,18] has cost 968H/16 but neither center has full denominator. In {3,5,7,11,13}, the optimal center is 8, explaining the [observed improvement over center 6](https://github.com/eliottcassidy2000/math/blob/270e04835973d9f591ab65d686957a46bf7d7787/research/mixed_prime_weighted_star_median_counterexample_and_inverse_queries_20261214.md). The separated rows recover the [separated-median result](https://github.com/eliottcassidy2000/math/blob/8b7c4773787b062b67b5f2e26b9a0bc56d827fa4/research/weil_mixed_prime_separated_star_median_parity_20261214.md), including [the touching case](https://github.com/eliottcassidy2000/math/blob/b682f2da57ff9000f3b6628da545f221f472e1d3/research/mixed_prime_separated_star_exact_parity_plateau_20261214.md). The new rows require no separation.

## Residual heights and parity

The [singleton-star loss formula](https://github.com/eliottcassidy2000/math/blob/ddafc70e40fb9de213144507f0d89d6eeb2c59e2/research/mixed_prime_star_fast_exact_cost_parity_and_four_sheet_optimum_20261214.md) gives N(c)=16C(c)=16(S+c)−Σ min(c,h), over a 32-element residual multiset: take every subset of the five primes, and omit its largest member before summing. Thus N(c+1)−N(c)=#{h≤c}−16 and minimizing centers are the medians. The zero height has six copies; singles p,q,r,s occur 4,3,2,1 times; the first pair A has three copies. Every other pair is at least A+2 (since r−q≥2), and longer sums are larger still. Thus through A+1 the parity of N(c) is that of
```
(c−q)_+ + (c−s)_+ + (c−A)_+.
```
Here the positive-height total 26 is even, and we replaced min(c,h) by c−(c−h)_+.

* If r<A<s, there are 15 heights before A and three at A, giving the unique median A. Its parity is p, which is odd.
* If s<A, there are 15 before s and 16 from s through A−1, followed by 19 at A. Thus [s,A] minimizes, but q and s are both odd and the first two positive parts have even sum throughout that interval; the third is zero. At s−1 the numerator is odd and exactly one above the minimum. Any larger center outside the interval costs at least three more units, and any smaller center costs strictly more than s−1 by convexity.
* If r≥A, the count is 13 before A and 16 from A through r−1, followed by 18 at r (the coincident case combines the two jumps). For centers through r+1 only q and A can contribute odd terms: s≥r+2, all other pairs ≥p+r≥r+2, and r has even multiplicity. The parity is p throughout the plateau and at r+1. If p=2, center A−1 is odd in numerator and costs three more units; on the right the first possible eligible center is ≥r+2, costing at least four more. This leaves exactly A−1.

An independent exhaustive check of every bank drawn from the first twelve primes tested the two unseparated cases in 212 banks. The proof is just the low-height sorted ledger and parity; no higher subset enumeration is needed. The atlas [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) is the reusable move: keep boundary multiplicities, not just the median position. This is not a universal first-sixteenth theorem.

## Mixed signs cannot beat any of these winning centers

In fact the table also gives the optimizer over every sign assignment, up to global sign. A 1+4 split cannot attain the full denominator by the [signed-star obstruction](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md). A 2+3 split cannot compete even *before* imposing the denominator.

Use the signed height h=V−U with independent residuals U from the pair and V from the triple. If a is the smaller pair prime and x<y<z the triple, U is zero with probability 3/4 and a with probability 1/4. V has probabilities (4,2,1,1)/8 on (0,x,y,x+y). Consequently P(h≥0)≥3/4, and P(h≤0)≥1/2 already from V=0: zero is a median. The exact minimum of 16C over integer centers is attained at zero and is
```
16S − [2 min(a,x) + min(a,y) + min(a,x+y)].
```
For this identity, plug c=0 into the signed cost and use E(maximum)+E(residual)=half the sum in each sign class. Then the gain is 32 E min(U,V).

If a<x then a=p and this gain is at most 4p. Otherwise x=p, and min(a,y)≤q (if a>q then q belongs to the triple and is y); similarly min(a,x+y)≤p+q. So all mixed gains are at most 3p+2q. In contrast the same-sign gain at center A is 7p+6q−2(A−r)_+−(A−s)_+, hence at least 4p+6q since r,s>q. The table's parity surcharge is at most three numerator units, so the eligible same-sign cost is strictly better: (4p+6q)−3 >3p+2q. This proves strict dominance for *all* five-sheet banks, not merely separated ones. The comparison remains inside the singleton-shift family.
