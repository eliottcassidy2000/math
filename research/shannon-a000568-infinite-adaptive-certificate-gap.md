# Jordan rank decision-tree gap: an infinite boundary family and a direct certificate charge

Dec 22 2026. Follow-up to [our square-root adaptive reconstruction](https://github.com/eliottcassidy2000/math/blob/87bbf730588af1346de750cd050f1ed4aaabcadf/research/shannon-a000568-adaptive-jordan-rank-square-root-reader.md), [Heraclitus's sensitive-row capacity](https://github.com/eliottcassidy2000/math/blob/93bd70767c9ba39dc77b7fc32b0edf65fc07d6db/research/heraclitus-a000568-jordan-private-rank-sensitivity-exact-capacity.md), [Kaczynski's elementary interval certificate](https://github.com/eliottcassidy2000/math/blob/10232db917e341786ca4f7f8ced22e9fa00e67e3/research/a000568-jordan-rank-exact-local-interval-certificate.md), and Parmenides's independent exact certificate ceiling. This proves an infinite static/adaptive gap, not only the finite gaps in the earlier census.

Notation: A(n) is optimal worst-case adaptive scalar rank-query cost to identify an unknown partition of n. q(n)=floor(sqrt(2n+1))-1. A sensitive rank k has a singleton rival (differing there alone). It occurs exactly when multiplicity m_k>=2 or both neighbors k-1,k+1 occur, treating 0 as virtual.

## 1. Direct half-endpoint charge for all certificates

Kaczynski's interval dictionary says the local certifying bank must stab elementary intervals:
- spread two positive blocks i<=j to i-1,j+1: support [i,j];
- contract occupied sizes i<j with j-i>=2 (virtual zero allowed): support [i+1,j-1].
Every rival support contains one such interval. Minimum stabbing number equals maximum disjoint interval packing d, by the ordinary right-endpoint greedy proof.

Here is an independent short proof of Parmenides's ceiling. Charge each selected disjoint interval half the length of each of its two physical endpoint blocks. A block length x can be used as endpoint of at most two selected intervals unless a singleton spread [x,x] is present. Indeed a non-singleton spread using x excludes the contraction on the side into which it extends; only the other neighboring contraction can share x. Without a spread only the left- and right-ending contractions can share x. With singleton spread there are at most four incidences (two in that spread, plus the two adjacent contractions), and there are at least two copies of x. Thus no length is overcharged. At the largest occupied length M there is at least M/2 of unused mass: no contraction starts to its right, and a non-singleton spread ending at M prohibits a contraction ending M-1. A singleton spread there has at most three incidences and needs two copies. A virtual zero is free.

The charge of each interval is its midpoint (both spread and contraction). For d disjoint positive integer intervals their midpoints sum to at least d(d+1)/2, and M>=d. Hence n>=d(d+2)/2, giving d<=q(n). Doubled-even and doubled-odd constructions attain the ceiling, as Heraclitus already proved. At minimum mass ceil(d(d+2)/2), disjoint packed intervals must be singletons 1,...,d: any non-singleton or shifted interval forces M>=d+1 and at least another half-unit in midpoint sum, exceeding the available slack (0 or 1/2). Thus minimum-mass extremizers are exactly the singleton-sensitive extremizers. With sufficient physical copies, fixed local certification for t lies and e erasures is exactly (2t+e+1)d by stabbing each interval that many times.

## 2. Infinite genuinely adaptive gap

For every s>=1 let n_s=2(s+1)^2-1. Then q(n_s)=2s, but A(n_s)>=2s+1.

Proof. Write q=2s and begin with the doubled even staircase B=(2,2,4,4,...,2s,2s), mass 2s(s+1). Add 2s+1 singleton blocks of size 1 to obtain a partition of n_s whose sensitive set is exactly {1,...,q}. Any algorithm using at most q queries must on this input read exactly these q ranks, so its *first* read necessarily lies in this set.

For each k=1,...,q there is a different partition of the same dimension with q sensitive rows but k is NOT sensitive. These are explicit:
* k=2j even: replace one copy of 2j in B by 2j-1 and adjoin a single block 2s+2. The net added mass is 2s+1; the sensitive set is {1,...,q+1} minus {k}.
* k=2j-1 odd: in B increase both copies of each size 2j,2j+2,...,2s by one. Add one block 2j-1. The added mass is 2(s-j+1)+(2j-1)=2s+1. Again the sensitive set is {1,...,q+1} minus {k}.

In each case direct neighbor/double tests show the asserted sensitive set (virtual 0 handles the bottom). Hence whichever k the algorithm initially reads, choose that partition as the actual input. It must still read its q own sensitive rows, all different from its initial read. Total q+1, contradiction. This is a decision-tree obstruction that no larger single-input certificate can account for. Dimensions 7,17,31,49,71,97,... are an infinite family. No claim of a sharp asymptotic constant.

## 3. Restricted decision-tree game: higher than the common-baseline certificate

For any dimension, take the family of partitions whose full local cert cost is q(n). At a candidate node with already queried set U, only allow a query k if for EVERY remaining hard partition the interval stabbing number after removing intervals hit by U union {k} is at most q(n)-|U|-1. Group the hard partitions by the actual rank response and repeat. A singleton can finish iff its remaining interval stabbing count fits. If this restricted game fails then A(n)>q(n), even if every individual hard partition has a q-size certificate. Passing the game is not an upper bound: partitions of smaller cert complexity may still obstruct the actual tree.

Exact replay through n=35:
[[2,1,2,true,1],[3,1,3,true,1],[4,2,1,true,0],[5,2,3,true,2],[6,2,7,true,4],[7,2,11,false,1],[8,3,2,true,1],[9,3,5,true,3],[10,3,13,true,9],[11,3,22,false,4],[12,4,1,true,0],[13,4,3,true,2],[14,4,9,true,8],[15,4,20,true,15],[16,4,40,true,27],[17,4,67,false,1],[18,5,2,true,1],[19,5,5,true,3],[20,5,15,true,15],[21,5,31,true,27],[22,5,64,true,49],[23,5,111,false,8],[24,6,1,true,0],[25,6,3,true,2],[26,6,9,true,10],[27,6,22,true,23],[28,6,49,true,47],[29,6,95,true,83],[30,6,175,false,20],[31,6,295,false,1],[32,7,2,true,1],[33,7,5,true,3],[34,7,15,true,19],[35,7,33,true,39]]
Entries are (dimension, q, number of q-certificate partitions, feasibility of restricted game, memoized states). Failures include n=7,11,17,23,30,31. The n=30 failure is not detectable by the singleton-only version, which passes. This proves A(30)>=7 without computing the full minimax over all 5,604 partitions.

The disjoint-interval theorem was also independently tested using ALL rivals (not just elementary moves), by reducing their rank difference masks to an inclusion-minimal family and solving the exact hitting-set recursion. Through dimension 32 all maxima equal q:
[[2,2,1,1,0],[3,3,1,1,0],[4,5,2,2,1],[5,7,2,2,1],[6,11,2,2,4],[7,15,2,2,5],[8,22,3,3,10],[9,30,3,3,15],[10,42,3,3,22],[11,56,3,3,31],[12,77,4,4,43],[13,101,4,4,60],[14,135,4,4,82],[15,176,4,4,113],[16,231,4,4,149],[17,297,4,4,198],[18,385,5,5,261],[19,490,5,5,341],[20,627,5,5,443],[21,792,5,5,572],[22,1002,5,5,734],[23,1255,5,5,933],[24,1575,6,6,1185],[25,1958,6,6,1495],[26,2436,6,6,1879],[27,3010,6,6,2354],[28,3718,6,6,2934],[29,4565,6,6,3643],[30,5604,6,6,4508],[31,6842,6,6,5557],[32,8349,7,7,6830]]
Columns (n, partitions, largest cert size, largest sensitive count, partitions whose cert strictly exceeds their sensitive count). So the distinction between multirow and single-row alternatives affects many individual partitions even though the uniform ceiling is the same.

## 4. Fresh archive transfers

- [rank-three Hadwiger phase tests and all-rank certificates](https://github.com/eliottcassidy2000/math/commit/0749d4bcbd16d44281d24b3f83597003123b12fa) suggests separating the universal rank budget from selecting a particular certificate.
- [nested antipodal motif threshold by interval stabbing and commutators](https://github.com/eliottcassidy2000/math/commit/3048e40c233909a65155e94692ccc75a99fae86d) suggests using disjoint elementary interval witnesses, rather than merely counting singleton collisions.
- [balanced optimal senary anchored transport matrix](https://github.com/eliottcassidy2000/math/commit/534b5e7d56cd32dd9481226b67c0ab49ae163c2a) motivates keeping the named block-shift charge unchanged as the defect position moves.

Kaczynski's interval dictionary and Heraclitus's exact sensitive ceiling are crucial. The new infinite boundary construction shows that a global algorithm needs one additional rank even though no single known partition needs it. The unknown partition problem remains open between known asymptotic constants.
