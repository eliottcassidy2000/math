# Modulo 20: exact irreducible blocks and a sharp recombination budget

The [modulus-20 saturation face](https://github.com/eliottcassidy2000/math/blob/f906a8cdbb22ddf47d9b06e7f09a7bc3a340efad/research/gilbreath-mod-twenty-primitive-slope-and-optimal-bank-polytope.md) describes optimal fixed banks that hit the fractional slope 59/42 exactly, and the [eventual decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/e40144601e55e2257076cff211e46ed2f67d0876/abstract-concepts/gilbreath-mod-twenty-eventual-optimal-block-decomposition.md) generates that face in distances 42 and 84. This gives the full factorization interval and the smallest size of a local refactorization that connects all decompositions of a fixed bank. It does not settle the first periodic distance for rounded optima.

Write the known injective linear parametrization as ((k,v,r,u,a,b)), where (k=D/42) and
```
ceil(9k/2) ≤ v ≤ 9k
0≤r≤11k−v,  0≤u≤2v−9k,  0≤a≤5k,  0≤b≤3k.
```
A block is irreducible if it is not a sum of two nonzero exact-slope banks. There are **3,120 irreducible blocks at distance 42 and 1,078 at distance 84**, and none at higher distance. At degree 2 precisely v=9 is irreducible: two degree-one blocks have v at least 10, and every integer v from 10 through 18 splits into two in [5,9]. Once v is split, each of the remaining four box capacities adds exactly, so its integer value splits as well. At v=9, u=0 and the other boxes have sizes 14, 11, and 7, giving 1,078 choices. At higher degree use the degree-1/2 generation already proved.

## Exactly how many distance-84 blocks can a bank use?

For any fixed bank ((k,v,r,u,a,b)), the possible numbers t of irreducible degree-two blocks among its decompositions into irreducibles are exactly the integers
```
max(0,5k−v) ≤ t ≤ min(floor(k/2), floor((9k−v)/9)).
```
Indeed the t degree-two blocks each have v=9; the other k−2t blocks each have v in [5,9]. The resulting possible total v is every integer from (5k-t) through (9k-9t). Conversely any such choice of the individual v's realizes the specified bank: split (r,u,a,b) independently across their additive capacities. In particular the endpoints do not depend on the four box parameters. There are always decompositions with the minimum possible t and with the maximum, not just either extreme.

## Local recombination: degree four is necessary and sufficient

Use a move that replaces a subcollection of irreducible blocks by another with the same total parameter vector. Its degree is the total k of the replaced subcollection (its total distance divided by 42).

At fixed t, every decomposition is connected to every other by pair moves of degree at most four. First match the v values of its degree-one blocks to a desired list. Transfer one unit of v between a pair of degree-one blocks whenever one has too much and the other too little; they stay in [5,9]. During a transfer the pair's total capacity in each of the four independent box coordinates does not change, so redistribute the pair's values to stay feasible. Once the v values match, transfer single units of (r,u,a,b) between deficient and surplus blocks, preserving each box capacity and the sum. A pair of degree-two blocks is the largest pair move, of degree four.

Whenever t is above its minimum, at least one degree-one block has v≥6, since (v>5k-t). Combine it with one degree-two block: their total has degree three and v between 15 and 18. It can therefore split into three degree-one blocks, again distributing each independent box coordinate by additive capacity. This degree-three move reduces t by one. Thus every factorization reaches the same minimum-t sector, where the pair moves connect it to any other.

Degree four really is required. At (k=4,v=18,r=u=b=0,a=2), both blocks in every factorization are degree two. The a-values (0,2) and (1,1) give different multisets of these blocks and all other coordinates match. A move of degree at most three can replace only one of the irreducible blocks at a time, so cannot change either multiset. Their first connecting move uses both distance-84 blocks, at total distance 168.

This is a discrete statement about the optimal mask readout, not a theorem about occurrence of masks among primes.
