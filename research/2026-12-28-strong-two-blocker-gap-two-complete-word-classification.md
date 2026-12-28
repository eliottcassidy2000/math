# Complete word classification for strong two-apex adjacent-blocker gap two

The [S3 swap register](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469) is a useful way to preserve the actual central edge. Here we classify ALL neutral-contact choices for two opposite adjacent blockers, not merely a displayed ladder.

Old sites 1,...,m are transitive. Let x_i,y_i be the bits for a→i,b→i. Fix exactly two adjacent opposite blockers at positions u,v=u+1, with (x_u,y_u)=(0,1), (x_v,y_v)=(1,0); all other contacts equal. Write L=u−1≥1 and R=m−v≥1. Define A and B by the neutral contacts:
    A=Σ_{j<u} 2^(u-j-1)x_j,
    B=Σ_{i>v} 2^(i-v-1)(1-x_i).
Thus A reads the left bank forward, B reads the complement of the right bank backward. Write g(t)=t+(t mod 2)=2ceil(t/2). Then exactly
    H(a→b)−H(b→a)=g(B)−g(A).
Both boards are strong iff x_1=1 and x_m=0, equivalently A∈[2^(L−1),2^L−1], B∈[2^(R−1),2^R−1]. Necessity: otherwise the first or last old site is a source or sink. Sufficiency: old-first reaches old-last, old-last beats both apices, both apices beat old-first; these routes encompass all old sites. Consequently the complete strong gap-two condition is |ceil(B/2)−ceil(A/2)|=1.

## Direct combinatorial proof of the seam

Nonconsecutive-apex paths cancel under reversal of the apex edge. A consecutive-apex path partitions the old sites into two increasing lists before and after the apex pair. If i is the last of the first list and j the first of the second, the split weight is 1 for j=i+1 and 2^(i−j−1) for i>j (other pairs impossible). Empty lists use i=0 or j=m+1, with x_0=y_0=0 and x_(m+1)=y_(m+1)=1. The signed contribution is (1−x_i)y_j−(1−y_i)x_j = (1−x_i)(y_j−x_j)+(y_i−x_i)x_j. Only the two blockers survive. For the noncontiguous splits, the earlier neutral bank gives −A and the later bank +B (the opposite blocker weights differ by a factor two); the internal blocker pair contributes zero in both possible orders. Consecutive cuts give 1−x_(u−1)−x_(v+1). Since x_(u−1)=A mod2 and 1−x_(v+1)=B mod2, the identity follows. No cycle-pack expansion or approximate counting is used.

## Consequences for the absolute Hamilton image

A gap-two family cannot supply a full macroscopic interval by varying these contacts. Each H is at least 2^(m−2): fix the consecutive apex pair, put the last old site before it and first old site after it, and distribute each other old site arbitrarily to the two increasing lists. Both endpoint contacts permit every assignment.

If L,R≥2 and |L−R|≥2, the g-ranges are separated by at least 4. Indeed for R≥L+2, g(B)≥2^(R−1) while g(A)≤2^L. For L=1 (or R=1) the same argument excludes imbalance once the other bank has length ≥4. Thus for sufficiently large m only balanced or near-balanced banks are possible.

* Equal banks L=R=t≥3. The bucket sizes of ceil(A/2), for A∈[2^(t−1),2^t−1], are 1,2,...,2,1. There are 2^t−4 choices for gap +2 and as many for −2. In particular the total is 2^(t+1)−8 (t=2 is a small exception, total2). Reverse and converse of the old chain exchange A,B and reverse the central apex arc; the same lower Hamilton count occurs on the two sign mates. Hence there are **at most 2^t−4 distinct lower counts** at fixed even total order n=2t+4, all at absolute height ≥2^(2t). The relative cardinality at that scale is O(2^(−t)). Exact state-DP enumerations attain the upper bound for every 3≤t≤13; injectivity beyond the converse pairing is not proved.
* Unequal banks L=t,R=t+1, t≥3. There are just four ordered solutions, all D=+2:
    (A,B)=(2^t−3,2^t), (2^t−2,2^t), (2^t−1,2^t+1), (2^t−1,2^t+2).
  This follows from the g intervals touching at a single endpoint. The reversed imbalance is their converse mate. In fact these four lower counts are distinct at EVERY odd total order n=2t+5≥11, and no other strong adjacent opposite-blocker words occur at that order. Their exact formulas, in the displayed order, are:
    F1=−11−42·2^t+(10/3)·3^t−(49/4)·4^t+(122/9)·6^t
    F2=−7−(45/2)·2^t+4·3^t−(19/2)·4^t+(46/3)·6^t
    F3=−7−(15/2)·2^t+12·3^t−(19/2)·4^t+28·6^t
    F4=−11−3·2^t+22·3^t−(49/4)·4^t+37·6^t.
  All consecutive differences are positive: the first two have only positive coefficients after subtraction; F4−F3=−4+(9/2)2^t+10·3^t−(11/4)4^t+9·6^t>0. Upper counts are each F_i+2. No claim about two nonadjacent blockers or arbitrary two-apex tournaments.

## Exact 18-state counting register and proof of the formulas

For one specified apex order a,b, assign the old sites in increasing order to lists before a, between a,b, and after b. Store l,q∈{0,1,2}, with 0 empty, 1 last site able to point to the following apex, 2 otherwise; r∈{0,1} is nonemptiness of the last list. At each contact x,y:
    assign left: l←1+x;
    assign middle: allowed if q≠0 or x=1; q←1+y;
    assign right: allowed if r≠0 or y=1; r←1.
Sum multiplicities, starting with (0,0,0). At finish accept l,q≠2, and q≠0 unless a→b. The total H is the sum of both apex orders with the appropriate central edge. This is an exact integer count of labeled directed Hamilton paths, not a transfer approximation.

For the four unequal-bank words the neutral repetitions are all 11 contacts, with two variable blocks of lengths t−c (c≤2), separated by fixed contacts. The 11-contact transition matrix has diagonal entries given by the number of saturated bins (l=2,q=2,r=1), in {0,1,2,3}. Every off-diagonal move strictly increases saturation count. Its diagonal blocks are scalar, so the minimal polynomial divides X(X−1)(X−2)(X−3). For each t≥3, the two repeated blocks therefore yield a linear combination of 1^t,2^t,3^t,4^t,6^t,9^t. Evaluating the exact register at six distinct t=3,...,8 uniquely determines these coefficients by an invertible Vandermonde matrix. This proves the displayed formulas for all t≥3 (the 9^t coefficient happens to vanish). Independent checks up to t=16 agree.

Exact register replay (all equal-bank solutions):
|t|words|distinct lower H|least lower H|greatest lower H|
|--:|--:|--:|--:|--:|
|2|2|1|259|259|
|3|8|4|969|4127|
|4|24|12|3553|54871|
|5|56|28|13569|642743|
|6|120|60|52993|6877159|
|7|248|124|209409|69288887|
|8|504|252|832513|671356231|
|9|1016|508|3319809|6342183383|
|10|2040|1020|13258753|58932483559|
|11|4088|2044|52994049|541717974647|
|12|8184|4092|211894273|4944238464391|
|13|16376|8188|847413249|44914059974423|

The seam formula was also checked on all 900 unconstrained neutral-bank assignments for 1≤L,R≤4, including independent full endpoint-subset Hamilton DP for L+R≤6. Reproducible pseudocode: iterate A in its strong interval and B in its strong interval satisfying |g(B)−g(A)|=2; decode bits of A in descending significance to the left, append 01, and append complemented B bits in ascending significance to the right; copy this x to y then replace the two central bits by 10. Use the register above and take min(H_ab,H_ba).

The distinction is the same as [signed arc-flip blocker decomposition](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), [cyclic cover composition](https://github.com/eliottcassidy2000/math/commit/6b6249342e2aa8fdd7563a74ba12634724d94f04), and [transpose collisions](https://github.com/eliottcassidy2000/math/commit/2f275a84794e4216b22b74f1a56d6eb4b3357138): a small seam difference does not create a dense absolute image. Strong regular ladders and Chan–Pak remain separate.
