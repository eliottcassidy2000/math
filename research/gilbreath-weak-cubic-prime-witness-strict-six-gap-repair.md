# The weak prime cubic witness needs six changed gaps to become strict

The [actual two-live-reversal cubic window](https://github.com/eliottcassidy2000/math/blob/b92016c9200f798ceced0f7c8e2beb813d253ecb/research/fermat-gilbreath-three-sign-cubic-weak-prime-realizations.md) has increasing-orientation half-gaps (1,2,3,4,5,6,10,17) after reversal. Fix its full signed reference, including the chosen label at the minority tie. In this oriented version the three negative labels are (4,0),(4,3),(6,1).

**Exactly six of the eight gaps must change** to realize this same sign pattern strictly, even over mere positive integers. With exactly six edits and full prime admissibility, the minimum span is **762**, attained by exactly two half-gap tapes:
```
(1,2,6,15,30,55,101,171)
(1,2,4,11,24,49,102,188).
```
The unconstrained strict wheel optimum [602](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md) does not retain these contacts. The output here is local prime admissibility; it does not claim either repaired tape occurs on consecutive primes.

## Why six edits are forced

The first three comparison rows have positive right-minus-left sign everywhere. The initial half-gap, first difference, and second difference are each at least one; every third difference is also at least one. Inverse prefix summation gives entry i at least 1+i+C(i,2)+C(i,3), with i starting at zero. This exceeds the observed weak half-gap at each position i=2,…,7. Thus the only two gaps that can remain unchanged are the leading 1 and 2 (the last 2 and 4 in prime units in the original descending tape).

## Exact wheel calculation with those two contacts fixed

Use the [span enumeration formula](https://github.com/eliottcassidy2000/math/blob/761ea9f592e66b7026d161bcea90e03e8bd85b69/research/gilbreath-three-sign-cubic-packet-sharp-prime-wheel-span.md) with x=y=0, since the starting entries in rows 0 and 1 must be 1. The five row-three entries a,b,c,d,e are positive, and the row-two starting entry is 1+l for l≥0. Enumerate under
```
92+35a+20b+10c+4d+e+56l ≤381.
```
Starting at (a,b,c,d,e), take four rows of absolute differences, requiring signs negative exactly at the two stated height-four sites and the height-six site and positive elsewhere. Invert the three lower rows by prefix sums starting from 1+l,1,1. There are 365 strict tapes in the cap (unrestricted strict minimum in this six-edit sector is span 530). Of those, 278 fail the endpoint wheel at 3, and another 85 at 5. Both survivors pass 7 and have span exactly 762. Their doubled prefix offset sets are (0,2,6,18,48,108,218,420,762) and (0,2,6,14,36,84,182,386,762). Either therefore supplies the six-edit upper bound and the sharp prime-wheel span simultaneously.
