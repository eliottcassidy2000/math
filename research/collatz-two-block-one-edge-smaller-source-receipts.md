# Arbitrarily long nonretreating Collatz packets with a one-edge smaller-source receipt

The [bulk descent compiler](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_bulk_descent_receipts_square_spine_height_code_20261209.md) finds a smaller seed reaching the same target at the same odd count. Its 15 example arrives at 20 after six shortcuts, with a five-step comparator from 7. A different certificate is already there: 13→20 in one odd shortcut. This generalizes to a positive-density set of arbitrarily long odd-run lengths, and the successful certificates have a precise rotation law. These are strict smaller-source receipts, not assertions that the original trajectory has itself gone below its starting value.

Use the shortcut T. Fix a≥1, b≥0, and the exact branch packet 1^a 0^b. All starts have the form
```
n = 2^a m−1,  m≥1,   3^a m≡1 mod 2^b.
```
When b=0 the congruence is vacuous. This packet does not require the next step after the horizon to be odd. Let η=log₂(3/2), q=2^b, and ρ=3^a/2^(a+b)=2^(aη−b). Then its landing is z=(3^a m−1)/q. It stays above the original n at every positive time whenever ρ>1: each initial odd step increases; during the trailing even run all the intermediate endpoints are at least z, and z=ρn+(3^a−1)/q>n.

**Classification.** The entire cylinder, except at most its least member, has a one-step route from a smaller positive source to the same z, while the original packet never retreats, exactly in the following coefficient-surviving sector:
```
b is even,     0 < aη−b < η .
```
Here the original packet is required to be coefficient-nonretreating (ρ>1). In this sector the alternative uses just one odd step regardless of a or b. Its source is y=(2z−1)/3, with exact cutoff
```
m (3·2^(a+b)−2·3^a) > 2^(b+1)−2.
```
In particular the old shortest fixed-count receipt and this one-edge receipt are genuinely different choices: at (a,b)=(4,2) they share the same 20 but their smaller sources are 7 and 13.

## Proof

At a landing z>n, the even inverse 2z is too large. An odd inverse exists iff z≡2 mod 3, which is iff b is even because z≡−2^(−b) mod 3. Substituting y into y<n gives the displayed cutoff. Its coefficient of m is positive exactly when ρ<3/2. On equality, a=1,b=0 is the only case and y=n; a negative coefficient cannot work either. The coefficient, if positive, is an even integer and at least 2. Thus the cutoff in m lies strictly below 2^b. The cylinder's successive m values differ by 2^b, so only the smallest might fail. The inverse is an exact positive odd integer. Both routes are to the same integer z, not merely to the same endpoint congruence.

There is at most one suitable b at a given a: it must be floor(aη). Since η is irrational, the phases aη mod 2 are equidistributed; equivalently each fixed nonzero Fourier coefficient of their empirical measure tends to zero by summing a finite geometric series. The successful phases comprise the interval (0,η) on the circle of length 2. The exact natural density of successful **run lengths** is η/2≈0.29248125, not a density assertion on starting integers. On those lengths the limiting y/n as the positive lift grows is 2ρ/3, and these limiting ratios are dense in (2/3,1). In particular the receipt applies for arbitrarily long fully expanding original horizons with a single reverse arithmetic seam. In a certificate DAG, validating the smaller y is still required.

Exact examples, using the first positive lift in each listed cylinder:
```
a    b       n         z         y
4    2      15        20        13
7    4     383       410       273
11   6  104447    141164     94109
14   8 3293183   3755378   2503585
```
All comparisons use the original n, not a reset local height. The [moving wrap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1d6b88a9585d84e690c7aac7cc380b2538cb35c4/abstract-concepts/collatz-strong-tournament-motif-alias-and-moving-wrap-certificate.md) witnesses y<n by a shared row-3 comparison (the direct forward packet has no such crossing). Registering z is the arithmetic seam. A named seam edge corresponds to a genuine second route; an unmarked triangle/pentagon total is not a substitute for it. This does not prove the existence of a smaller-source receipt for every integer or the truth of Collatz.
