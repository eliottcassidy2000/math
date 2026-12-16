# A stronger one-name puncture: at most 84 rows on either side

Let a thirteen-coordinate crown satisfy the two directed differences of size at least two. Split rows into low (weight at most six) and high (weight at least seven). For every named coordinate, the number of low rows **containing** it is at most **84**, and the number of high rows **missing** it is at most **84**. Thus any 195-row bank has at least **27** rows on the wrong side of every attempted separator (a low row missing the name or a high row containing it). This is a structural cut for the [current 166–195 bracket](https://github.com/eliottcassidy2000/math/blob/f3c847ab11b546c293a179300cf17b8e40e949ea/research/gilbreath-thirteen-wheel-capacity-195-named-deficit-ledger.md), not a claim that 195 is impossible. It strengthens the one-name puncture in [Littlewood's exceptional-coordinate test](https://github.com/eliottcassidy2000/math/blob/05d8c2ea1a93710a28e572058f30eed825e68ff5/research/littlewood-gilbreath-thirteen-wheel-196-one-exception-exclusion.md).

## Puncture and sum actual incidences

It suffices to show that no compatible family of 85 subsets of twelve points has sizes at most five. Indeed, puncture the fixed name from the low rows containing it. For the high rows missing it first complement and then puncture. In either operation both directed differences within the selected family are preserved.

Write a_w for the number of punctured rows of size w. A compatible family with more than one row cannot contain sizes 0 or 1. All immediate lower shadows are distinct and together form an antichain: a containment between two shadow elements from different rows would make one of the directed differences at most one. The Lubell bound in units of 1/990 therefore charges a w-row by 990 w/C(12,w−1). At w=2,3,4,5 the charges are 165,45,18,10. In an 85-row family a two-set already exceeds the entire budget together with 84 other rows. For the remaining sizes,
```
35 a3 + 8 a4 <= 140.                         (1)
```

A named triple lies in at most four five-sets: their remaining two-point sets must be disjoint among nine outside points. If a three- or four-set contains the triple, no other row containing that triple is permitted. Charge a triple one for each five-set containing it or four for the one smaller row that contains it. Now fix a pair Q and sum this charge over its ten triple extensions. If b_w(Q) counts the w-sets containing Q, this gives
```
3 b5(Q) + 8 b4(Q) + 4 b3(Q) <= 40,
b5(Q) + 2 b4(Q) + b3(Q) <= 13.               (2)
```
Summing (2) over the eleven pairs incident with a point gives 4 b5(i)+6 b4(i)+2 b3(i)≤143, hence ≤142 by parity. Summing over all twelve points gives the global bound 10 a5+12 a4+3 a3≤852.

## Excluding 85

- If there is exactly one three-set, it blocks every five-set through any of the 28 triples containing at least two of its points. Thus at most floor((220−28)·4/10)=76 five-sets remain. To reach 85 requires at least eight four-sets. The global bound instead gives 850+2 a4−7≤852, so a4≤4.
- If there are at least two three-sets, they intersect in at most one point. The two lists of 28 blocked triples overlap in at most four entries: if the three-sets intersect, an overlapping triple uses the common point and one other point from each. Thus at least 52 triples are blocked and at most floor((220−52)·4/10)=67 five-sets remain. At least 18 rows then have size three or four, including at least two of size three, so the left side of (1) is at least 8·18+27·2=198, impossible.
- With no three-set, the global bound gives a4≤1. If a4=0, each point belongs to at most floor(143/4)=35 five-sets, giving at most 84 overall. If a4=1, (2) after summing on each star allows at most 34 five-sets through each of the four points of that row and 35 through each of the other eight points. That gives at most 416 five-set incidences, short of the 420 needed for the other 84 rows.

This proves the size cap for any punctured family, without a sorted-profile assumption, a search, or the corrected pair tariff.

## Feed the cut back into central-weight profiles

At size 195, [Euclid reduces the weights to 5,6,7,8](https://github.com/eliottcassidy2000/math/blob/25cd615e03b95b77adbf14c8c25fb080653ac6cb/research/gilbreath-crown-puncture-four-forces-four-central-weights.md). If i is the low degree at a name and d is its number of weight-five rows containing it, the puncture yields the additional linear inequality **10i+2d≤852**. The complementary inequality is **10(y−j)+2(E−e)≤852**, where j is the high degree, E counts all weight-eight rows and e counts those containing the name. Both inequalities use the named deficit/excess in the same frame. In particular degree 84 can carry at most six such nonordinary rows on the corresponding punctured shore. These are necessary constraints to add to the 195 ledger, not a substituted bound on its total shadow.

## Saturation in the central-weight case

[Lagrange independently proved the 84-row cap](https://github.com/eliottcassidy2000/math/blob/e30b225d409d9f5f478837b54b78a830aebb4807/research/gilbreath-crown-punctured-mixed-five-set-cap-84.md). The 195 case has only punctured sizes four and five; the exact pair loss now gives a stronger **near-equality condition**: **84 punctured rows must all be five-sets, and 83 punctured rows can contain at most one four-set.**

Let f and d be the numbers of five-sets and four-sets, and let h_{ab} count the four-sets through a pair ab. The first inequality of (2) bounds the five-set degree of ab by floor((40−8h_{ab})/3). Its loss from 13 is at least ceil(5h_{ab}/2). Sum over pairs and use sum h_{ab}=6d:
```
10 f + 15 d <= 858, hence 10(f+d)+5d <= 858.
```
In particular d≤3 at total 84 and d≤5 at total 83.

At a point a, let h count the four-sets through it. The eleven pair-degree caps sum to 143 minus their losses, and this bounds four times the five-set degree of a. For h≤3, each of the h four-sets would individually lose three units at each of its three pairs through a. Two four-sets may share at most one such pair. The total loss is therefore at least 9h−C(h,2): on an individual pair the savings against charging three separately per four-set are bounded by C(h_{ab},2). It follows that the five-set degree is at most 35−2h for h=0,1,2,3. For h=4,5 use the weaker loss ceil(15h/2), giving upper bounds 28 and 26. In either case through h=5 the bound is at most 35−7h/4. (The four-set losses used here are exactly the integer floor losses, not the defective tariff from the previous replay.)

Summing that weaker bound over the twelve points gives 5f+7d≤420. At total 83 this gives d≤2, so now every h≤2 and the sharper bound gives 5f+8d≤420, whence d≤1. At total 84 the first pass already gave d≤3, so the sharper bound applies immediately and forces d=0. In the named 195 ledger this says **a low degree of 84 forces no weight-five row through that name; a low degree of 83 permits at most one**. Apply the identical test to complemented high rows, counting only the weight-eight rows missing the name. The unrestricted 166–195 bracket is unchanged.
