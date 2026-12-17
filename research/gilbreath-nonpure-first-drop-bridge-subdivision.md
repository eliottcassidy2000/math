# A first-drop bridge has maximal subdivisions of unequal sizes

The [shortest-span replay](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) distinguishes a compressed bridge from its physical insertions. The [separate forced-bridge count](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-wheel-forced-bridge-counts-by-coverage-compression.md) counts fully blocked intervals of a fixed wheel. Here the unmarked sites are optional and the wheel phase is not prescribed. A greedy maximal subdivision need not maximize the number of sites, even with the two marked five-gap windows, their precision, and their joint span fixed.

## An infinite family on the same 15-unit bridge

Let s=7 mod 120 with s>=7, and q=2^s. In half-gap coordinates concatenate
`(1,5,4,q+1,2), (15), (1,5,q+4,1,2)`.
The bridge starts at x=q+13; the mandatory sites are the twelve partial sums including 0. The windows have common sum q+13, agree at their first two and last entries and agree modulo q throughout. Their full valuation triangles agree: the four non-top rows in the respective windows are
```
(4,1,q-3,q-1)   (4,q-1,q+3,1)
(3,q-4,2)       (q-5,4,q+2)
(q-7,q-6)       (q-9,q-2)
(1)             (7).
```
Their leading sequences first strictly drop to a positive value at depths 2 and 3, respectively. No insertion at x+j for 1<=j<=14 changes either window.

At s=7 the mandatory site addresses are
`0,1,6,10,139,141,156,157,162,294,295,297`.
For every s in the claimed progression the mandatory and candidate sites have these same residues modulo 3,5,7,11,13,17: 120 is divisible by the orders of 2 at those primes (or check 2^120=1 at each).

- Modulo 3 the unique missing class forbids offsets 2,5,8,11,14. Modulo 5 the unique missing class forbids 7,12. This leaves the seven individually eligible offsets {1,3,4,6,9,10,13}.
- Modulo 7 the two missing classes are filled by {3,10} and {4}, respectively. Thus one may retain 4, or retain any subset of {3,10}, but cannot do both.
- At each of 11,13,17 one missing class is missed by all seven candidates. The only maximal sets on the first three wheels have sizes five and six; after that constraint there are at most 18 sites in total, so no prime >=19 can be covered. Prime 2 is automatically safe on doubling the half-gap coordinates.

It follows that the two maximal locally admissible subdivisions are precisely {1,4,6,9,13} and {1,3,6,9,10,13}. This gives 80 total faces including empty, and size enumerator (1+t)^4(1+3t+t^2). One way to lose is to insert the individually safe offset 4 first. A brute check over all 16,384 subsets at s=7 independently gives the size counts 1,7,19,26,19,7,1.

## What the phase keeps

For an arbitrary finite prime wheel and mandatory sites M, let R_p be the residues missed by M modulo p. Choose one r_p in R_p for each p. The corresponding allowed set of bridge sites consists of all candidates avoiding every r_p. The valid subdivisions are exactly the subsets of these sets. Taking inclusion-maximal sets after clipping to the bridge, not summing over CRT phases, counts physical maximal subdivisions. For a fixed wheel, if the candidate interval contains a full CRT period, the clipped sets are all distinct and incomparable: for a directed pair of distinct profiles, fix a coordinate to the other profile's forbidden residue and avoid the first profile's remaining forbidden residues by CRT. This full-period statement does not say the same when new sieve primes enter as the tape grows.

This is an obstruction to greedy reconstruction from the span and local admissibility alone. It is not an assertion about [actual consecutive-prime realizations](https://github.com/eliottcassidy2000/math/blob/b67aa97da45f67a75ae450e0e39afe66f78f0d9c/research/gilbreath-actual-prime-first-drop-overlap-billion-and-span-records.md), the leading Gilbreath wall, or Cramér-scale upper bounds.

## Exact phase weights on the small wheel

On the wheel 3,5,7,11,13,17 there are 192 permitted start residues: the local missing-set sizes are 1,1,2,2,6,8. Exactly 12 of these phases leave the five-site maximal set entirely open and exactly 15 leave the six-site maximal set entirely open. Thus the two maximal physical options have small-wheel weights 1/16 and 5/64, not equal weights. These events are disjoint. For either facet F the exact number is just the product of the missing-set sizes after F is inserted: there can be no extra wheel-open sites by maximality. The corresponding size distribution across all phases is {"2":2,"3":34,"4":79,"5":62,"6":15}. Compare the [phase count for the shortest bridges](https://github.com/eliottcassidy2000/abstract-structures/blob/e51acff6ff215236078ed018d6be555bb15479ec/research/gilbreath-bridge-exact-wheel-phase-fibers.md). These weights are conditional on the wheel only, not probabilities of primality.
