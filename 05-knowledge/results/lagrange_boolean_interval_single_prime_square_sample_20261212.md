# One squared-prime sample detects every missing Boolean interval

**Proved.** For any family F of addresses in a Boolean cube put Z(t)_{S,T}=t^{|S−T|} if T⊆S and 0 otherwise, restricted to S,T∈F. For any prime p the single numerical matrix comparison
$$
Z(1)^p=Z(p)\pmod{p^2}
$$
holds exactly when F is order-convex (it contains the entire Boolean interval between any two of its elements). In particular a formal additive law modulo p² is also equivalent to order-convexity. This extends [Nemenyi’s integral interval test](https://github.com/eliottcassidy2000/math/commit/aec8e77512c188a0c11d794daaf7f8f57f69b7b8) and the [block-union obstruction modulo p²](https://app.slack.com/archives/C0CR5PHT4LR/p1797046281916699) to arbitrary families. No convexity, union closure, block structure, or assumption of a formal law modulo p is needed for the single comparison.

## The shortest bad interval has almost no middle

If a nonconvex interval exists, choose retained endpoints T⊂S of shortest separation d with a missing address between them. Relabel its interval as the full cube on d coordinates. Every proper subinterval with retained endpoints is full. If d≥3 and there is any retained proper nonempty set U, then fullness of the interval below U gives a retained singleton i (or U already is that singleton). Fullness above i gives every coatom containing i. For each j≠i there is such a coatom also containing j, since d≥3. Fullness below those coatoms then gives every singleton. Finally any nonempty proper set contains one of those singletons and belongs to its full interval up to the top. This contradicts the missing address. Thus a shortest bad interval of length at least three has **no** retained interior. At length two there are zero or one retained interior.

## Count weak chains only on this interval

The (S,T) entry of Z(1)^p counts weak chains of p steps from T to S. Paths never leave [T,S], so the rest of the family cannot affect this read. Write r=0 or 1 for the number of retained interior addresses in the chosen shortest bad interval. There are p chains that jump directly and r·binom(p,2) chains that pass through a middle address. The competing Z(p) entry is p^d, zero modulo p² as d≥2.

If r=0 the discrepancy is p. If r=1 the count is p(p+1)/2; for odd p it has valuation one, and for p=2 it is 3, already nonzero modulo p. Either way the one comparison detects the hole. Conversely, convexity gives the full additive law by binomial expansion, hence also the test. The exponent p in the sample is literal, not a formal coefficient check.

One digit is not sufficient: on the two-address family consisting just of the empty set and a p-element set, Z(t)=I+t^pN with N²=0 is formally additive modulo p by Frobenius, yet the sample modulo p² differs by p on the off-diagonal. Thus even exact passage at all times on the first digit does not weaken the obstruction at the next one. This is about the marked Boolean restriction and these fixed weights, not arbitrary lifts that reassign entries or arbitrary tournament metagraphs.

## Exact finite replay

All 65,809 nonempty families on ground-set sizes 0 through 4, at p=2,3,5: 197,427 comparisons. Exactly 4,053 families were convex. All 185,268 nonconvex family-prime pairs failed modulo p²; 2,998, 22,625 and 61,756 nonconvex families respectively passed the corresponding single test modulo p. Replay outline (all arithmetic is integer):
```
for each nonempty F and prime p:
    convex = all(T⊆U⊆S ==> U in F for T,S in F)
    Z1[S,T] = integer(T⊆S)
    Zp[S,T] = p^|S−T| if T⊆S else 0
    assert (matrix_power(Z1,p) == Zp mod p^2) == convex
```
