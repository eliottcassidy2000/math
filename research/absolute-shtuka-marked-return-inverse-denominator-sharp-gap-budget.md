# The sharp inverse denominator is the sum of clipped Smith gaps

Complement the [forward denominator law](https://github.com/eliottcassidy2000/abstract-structures/blob/cb8f38ab8c9d7b2f13ff611210f861e40288a140/abstract-concepts/marked-return-full-p-adic-denominator-law.md). Let A=diag(p^(a_1),…,p^(a_r)), with a_1≤…≤a_r, and B∈GL_r(Z_p). Define the forward denominator h(B) as the smallest h≥0 for which p^h A B A^(-1) is integral. Put d_k=a_(k+1)−a_k.

For the fixed Smith word and any forward budget h, the exact largest possible *inverse* denominator is
```
max { h(B^(-1)) : h(B)≤h } = Σ_(k=1)^(r−1) min(d_k,h).
```
Every integer between zero and this maximum occurs. In particular reversal can cost (r−1) times as much even though the return is unimodular on its original chart. Conversely even a huge Smith spread cannot amplify h when there is only one nonzero gap.

## An intermediate lattice gives the upper bound

Construct an intermediate Smith word a' with consecutive gaps (d_k−h)_+. For i<j the new gap a'_j−a'_i is no larger than (a_j−a_i−h)_+: the sum of positive parts of the individual gaps after subtracting h is at most the positive part after subtracting h only once. Thus all the divisibilities on B from the forward h-test imply that A' B A'^(-1) is integral, where A'=diag(p^(a'_i)). Below the diagonal nothing further is needed. Its determinant is a unit, so its inverse is integral too.

To return from A' to A use the diagonal exponent difference word a−a'. Its consecutive gaps are min(d_k,h), so the maximum additional denominator is their sum. This proves the bound without any probabilistic or generic assumption.

## Sharp chain and every intermediate value

Choose integers b_k in [0,min(d_k,h)] and put
```
B = I + Σ_k p^(d_k−b_k) E_(k,k+1).
```
The forward budget is at most h. After conjugation by A, each successive chain edge has weight p^(−b_k), whereas the inverse contains the unique full chain from 1 to r with coefficient (−1)^(r−1) p^(−Σ b_k). Every shorter segment has at most this denominator. Hence h(B^(-1))=Σ b_k, and choosing b_k throughout their intervals realizes every integer in the claimed range. For example with A=diag(1,p^d,p^(2d)) and B=I+E_12+E_23, the forward cost is d and the inverse cost is 2d.

In the multiple-return marked equations even making every local B_i the same does not remove this effect: all overlap differences then vanish, but the forward and inverse conjugate may have different costs. Thus this is a separate directional obstruction from disagreement across charts. It is a statement about an ordinary marked lattice, not an arithmetic Frobenius or absolute shtuka construction.

As a finite check, all rank-three matrices with entries chosen from 0,1,2,3 and odd determinant satisfy the bound for the five exponent profiles (0,1,3), (0,2,3), (0,3,3), (0,1,2), (1,2,3), using adjugate minors for the inverse valuations.
