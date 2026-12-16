# A ternary table layer has a unique shortest shortcut return

On either sign, if two table labels are divisible by 3^h, their positive shortcut lag is at least **h**. The bound is exact and the shortest word is unique: **1 for h=1; 1^(h−2)01 for h>=2**, with 1 denoting odd plus its forced first halving. This is a statement in the shortcut clock, not a claim about global minimal duration in the full clock. The shortest shortcut word has full duration 2h−1 for h>=2.

The classification gives more than a spacing bound: a run of minimum-gap returns transports a named residue by one affine map. On a fixed seed there are only three ways to repeat such returns indefinitely, namely standard-cycle seeds on the two rails listed below. It does not force a prime-power mark to recur on a candidate escaping orbit.

## Exact carry and unique word

For the moving signed table label m=4x+s, a shortcut step reads
```
m' = 3^b (m+s)/2.
```
Thus for a length-k word 2^k m_k=3^o m_0+s C_k, with C_0=0 and
```
C_(j+1) = 3^b_j (C_j + 2^j).
```
For k>0, C_k is positive and odd. Its unique maximum is the all-ones word, for which C_k=3(3^k−2^k)<3^(k+1). If both labels are zero mod 3^h, then 3^h divides C_k. This proves k>=h.

When k=h, the odd carry bound forces C_h=3^h. For h>=2 the last bit cannot be 0: it would require C_(h−1)=3^h−2^(h−1), above its maximum 3^h−3·2^(h−1). Hence the final bit is 1, giving C_(h−1)=3^(h−1)−2^(h−1), which is not divisible by three. Its own last bit must therefore be 0. Now C_(h−2)=3(3^(h−2)−2^(h−2)), the unique all-ones maximum. The h=1 calculation is immediate. Both signs realize the word at arbitrarily large labels initially divisible by 3^h: the required x modulo 2^h from the shortcut parity bijection and the required x modulo 3^h from the initial label combine by CRT. For h>=2 the resulting final table has valuation exactly h (not a higher layer), as shown next.

## Saturated run on one fixed label

Write m=3^h u. At each unique shortest return the new u is
```
u'=(a u+s)/b,      b=2^h,
a=3 if h=1;  a=3^(h−1) if h>=2.
```
For h>=2 the numerator is a unit modulo 3. Set D=a−b, an odd nonzero integer. The scaled quantity D u+s is multiplied by a/b along a shortest-gap step. A run of R such returns on one initial u requires b^R dividing D u+s, so unless it is zero its length satisfies
```
R <= floor(v_2(D u+s)/h) <= floor(log_2 |D u+s|/h).
```
This does not separately choose a new seed at each return. If D u+s=0, positivity and the defining label give precisely:
- h=1, minus sign, u=1, x=1;
- h=2, plus sign, u=1, x=2;
- h=3, minus sign, u=1, x=7.
Their shortcut words actually repeat: the minus fixed point at 1, the plus 2 -> 1 -> 2 cycle, and the minus 7 -> 10 -> 5 -> 7 cycle. For h>=4, D>=11 so no positive integer u solves the fixed-point equation. Thus nonperiodic fixed seeds cannot persist forever at the minimum gap. Shortest-return bursts of any finite length are still possible using their appropriate positive CRT lifts.

## All-horizon use and scope

The [prime-layer budget](https://github.com/eliottcassidy2000/math/blob/78e0148f0b763172d3e6237e55c63594c1207deb/research/collatz-shared-prime-power-quotient-spacing-budget.md) sums charges independently across prime powers of one fixed initial table. In shortcut time the 3^h layer now contributes at most 1+floor((T−1)/h) to its hit count in T time indices, and equality across a whole run entails the rigid repeated word above. The [deep suffix isometry](https://github.com/eliottcassidy2000/math/blob/9a02338131540e0df9dce2c9512e4a8642f9b223/research/collatz-deep-persistent-suffix-isometry.md) concerns a different sampling clock (consecutive odd states). Here arbitrary intervening even and odd shortcut steps are allowed. A full-clock optimum could involve a longer shortcut word with fewer odds, so the shortcut result alone cannot settle the full-clock optimum.

Archive transfers: [marked Newton stages](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivate separating minimal depth from the actual residual digit; the [Rule 30 fold pin](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) suggests reading the one non-extremal seam rather than pooling all symbols; the [27-clock Smith comparison](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) cautions that a modular clock need not lift to a persistent positive seed (the exceptional integer 7 is specifically proved here).
