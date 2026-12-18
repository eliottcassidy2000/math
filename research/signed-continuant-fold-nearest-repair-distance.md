# Nearest sign repair to a dyadic continuant fold

The [fold rigidity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/9d68080f29577612427eccf2f47b24148c557a47/concepts/rooted-cycle-observations/signed-continuant-fold-rigidity-and-dyadic-census.md) identifies which sign words at length n=2^k−1 give a monomial modulo 2^a. Here is the exact number of physical sign edits needed to pass, and the full distance distribution.

Put j=min(a−1,k). The j-fold sign constraints divide the physical positions into independent signed blocks. Their sizes are
```
1,2,4,…,2^(j−1) once each;
2^j repeated 2^(k−j)−1 times.
```
The first blocks come from the free centers of successive folds and the repeated blocks from the remaining free word. Each further fold duplicates every position of the reduced word, changing its sign in the reflected copy, and contributes one free center. This proves the block list by induction, including j=0 and j=k.

Gauge each block by any fixed passing reference, leaving one common sign per block. If a size-b block has u positive gauged entries, the exact edit cost is min(u,b−u), attained by choosing its majority. The # nearest passing words is 2^t where t counts the tied blocks. Summing gives the covering radius (n−1)/2 for every j≥1 and radius zero for j=0: there is exactly one singleton when j≥1, and every other block is even. In a uniform input the costs are independent, and the exact integer distance enumerator is the product, over the displayed blocks, of
```
sum_{u=0}^b binom(b,u) z^min(u,b−u).
```
At length 15 and full precision, sizes 1,2,4,8 give radius seven. With only the first fold required, sizes 1 plus seven pairs also give radius seven, but different distance and repair-count distributions. The worst-case edit budget alone loses the depth.

An exact depth/read distinction: if a j-fold word is given, its distance to the (j+1)-fold class is 2^j times the number of failed opposite-reflection pairs in the remaining word. Every such pair consists of disjoint size-2^j blocks with already consistent internal signs. Exactly one whole block must change; different failed pairs never interact. This is a noiseless physical-edit statement for signed continuants, not an arithmetic section theorem.
