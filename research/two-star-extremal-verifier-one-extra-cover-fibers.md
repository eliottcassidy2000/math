# Exact labeled one-extra cover counts for the two-star verifier

The [largest-period paired two-edit banks](https://github.com/eliottcassidy2000/abstract-structures/blob/b0887f9e83e8946f70f31641c5b7edc0c9b0fb64/abstract-concepts/two-edit-paired-verifier-exact-largest-period.md) consist of two opposite stars. Their [support price is 2P−2](https://github.com/eliottcassidy2000/math/blob/1b29667c78d738de188de70668b7cd777c485cc3/research/two-edit-largest-period-exact-support-cost.md), and their [cost at any gap is exactly 2k+1](https://github.com/eliottcassidy2000/math/blob/2413bf32d945e50a20fb92ba7078f88eea42fae4/research/singleton-two-star-period-extremizers-one-bit-defect.md). The same number 2P−2 counts the **labeled** covers of cost 2k+1 at every positive exact level. There is a short formula for the whole fiber, including the gaps where these covers are optimal.

## Count only the admissible leaf changes

Let m be the number of left leaves on the first star and n the number of right leaves on the second star. Write G=mn−1 and P=m+n+2. At total 2k+1 the two base shores have weights k,k+1. If the left is heavy, every edge has left weight equal to right weight or one greater. Let u be the right center, v the left center, and choose a of the m left leaves to be u+1, with the other leaves u. Choose b of the n right leaves to be v−1, with the other leaves v. Then
```
m u+v+a=k+1,     u+n v−b=k,
G u=(n−1)k+n(1−a)−b,
G v=(m−1)k+mb+a−1.
```
A pair of counts a,b (0≤a≤m and 0≤b≤n) contributes binom(m,a)binom(n,b) if the two centers are nonnegative integers and b>0 implies v≥1. Equivalently find the integers s in [0,n(m+1)] satisfying
```
s≡(n−1)k+n (mod G),
```
and express each as s=na+b with the stated bounds. For m,n≥3 there are at most two s and at most two representations for each, so at most four binomial products per heavy shore. Swap m and n for the right-heavy count. This counts multiplicity vectors, not query orderings.

For a direct cover, take u=floor(((n−1)k+n)/G), v=ceil((k−u)/n). Then 0≤u≤k, and u is the largest integer with m u+ceil((k−u)/n)≤k+1. Increasing u by one raises that expression by m or m−1, so the leftover a is in [0,m−1]. The ceiling makes b∈[0,n−1], and if v=0 then b=0. This verifies feasibility also without a coprimality assumption.

## Exact periodicity except at the origin

Assume m,n≥3 and gcd(m−1,n−1)=1. The exact levels are multiples of G. Increasing k by G increases u by n−1 and v by m−1, preserving all residue candidates a,b. To count which candidates are already feasible at a reduced residue 0≤k<G, note that the numerator for v is at least −1, so every integral v is nonnegative; v=0 forces b=0. The numerator for u is at least (n−1)k−mn. For k≥1 this is strictly greater than −G, so every integral u is nonnegative. Thus at each nonzero residue all one-extra covers are identified, label by label, by translating the two center weights and all their associated leaves.

At k=0 the only integral but inadmissible pair with u negative is u=−1, v=1, a=m, b=n−1: solve n(1−a)−b=−G in the bounds. The shift by G makes this pair feasible; its multiplicity is n. The right-heavy mirror adds m. There are exactly P one-read covers at k=0 (choose any single probe), whereas each positive exact level has P+m+n=2P−2 one-extra covers. Thus the count function is periodic after the origin, even though the specific covers are not the same. For the 33-probe extremizer with period 239, there are exactly **64** such covers at each positive multiple of 239.

Exact integer evaluation checked the residue translation law in 37,086 cases over all coprime imbalances with 3≤m,n≤22. At a positive exact level the support-price equality is in fact a named bijection. On the left-heavy shore the congruence permits just three patterns: (a,b)=(0,n),(1,0),(m,n−1). Match (0,n) to the base left shore. In (1,0) match the unique raised left leaf to its swap report adjacent to the base left shore; in (m,n−1) match the unique *unlowered* right leaf to the swap report on that same side involving this leaf. Reflect for the right-heavy shore. This uses every report exactly once. At the origin the third pattern on each side is missing; the count drops by exactly the number of leaves.
