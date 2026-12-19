# An exact two-offset obstruction for arbitrary Rule 126 time sets

The [four-term progression obstruction](https://github.com/eliottcassidy2000/math/blob/4105b4151b92a8c307c43a39257c614f55ca7178/research/cauchy-rule126-four-term-progressions-forbidden.md) asks what remains for nonarithmetic sets of named times. Fix one fine Gray panel with k low offset bits and one live coarse offset, as in the [joint incidence theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/603a717653fda3b7094240b412af54d52f682d7d/abstract-concepts/rule126-joint-live-columns-gray-incidence.md). Any set R of offsets, four or more, appears together in one column **iff no pair** r,s in R satisfies
```
r & s & ((r >> 1) XOR (s >> 1)) ≠ 0.
```
The shared upper bit cancels in the difference. Thus every infeasible set has a two-offset certificate, even when the gaps are not arithmetic. For example 0,1,2,7 fails (1 and 7 disagree at bit 0), whereas 0,1,4,5 works. These examples use k≥3 and a fixed live coarse offset. If the set passes, the exact number of common live columns is 2^(k−popcount(OR R)).

Indeed, offset r fixes Gray coordinate g_j to 1 XOR r_(j+1) precisely when r_j=1. An inconsistency therefore occurs exactly when two offsets fix the same coordinate differently. If none occurs, the union of the selected coordinates has the stated size and all other coordinates can vary independently. This statement concerns one aligned subdivision and a common coarse offset, not arbitrary mixing of different coarse blocks without their boundary bits.

## Counting all compatible time banks

For h ordered offsets, repetitions allowed, scan their bits from high to low. Let a be the number of ones among the h bits at the preceding, higher position. The next column of bits selects b offsets. All selected positions must lie among the previous ones or among the previous zeros, with the empty selection counted only once. Hence the transition is
```
T_(a,b) = binom(a,b)+binom(h−a,b) − [b=0].
```
Start at a=0 or h according to the common upper bit (the two initial rows of T are equal). The sum of the row after k steps counts every compatible ordered tuple. To restrict to distinct offsets, invert the partition of labels by equality: the tuple counts f_h satisfy f_h=Σ_j S(h,j)g_j, where g_j counts ordered distinct tuples and S is a Stirling number of the second kind. For h=4 the ordered counts with repetitions at k=1,2,3,4 are 16,146,1344,12356.

For comparison, the [named time-offset inverse](https://github.com/eliottcassidy2000/math/blob/7ab9a2e4d7f4d50ff2bf95b2fedfb019c5a5714e/research/weil-rule126-gray-incidence-unimodular-inverse.md) separates all column weights, but the pair law here is a compatibility test, not inversion. The [observer-boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) explains why one must keep the coarse Gray boundary fixed; the [shared residue dependence law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/13de0d7ce26d0b6eed7406e8fc3c1f20c9aed717/research/weil-marked-residue-one-dimensional-tests-matroid-law.md) gives a contrast, where pair consistency does **not** in general rule out higher-order dependencies. Verified 74,954 exact ordered tuples for k,h=1,…,4. This is a public Rule 126 control, not a statement about Rule 30's fixed center.
