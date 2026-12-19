# A length-independent exceptional-set exponent for Erdős 367 and 935

Fix block length k and write A(n)=∏ B₂(n+i) for 0≤i<k. By the [finite local conversion](https://github.com/eliottcassidy2000/math/blob/b4e1adf745ace796e87df19c736398377bee3dce/research/erdos-367-935-exact-periodic-powerful-part-correction.md), the block powerful part C(n) differs from A(n) by a fixed bounded periodic factor. Unconditionally, for X≥2,
```
#{n≤X : A(n)>X^(1/2)} ≪_k X^(3/4) (1+log X)^(k−1).
```
With a different constant the same bound holds for C(n)>X^(1/2). In particular the number of counterexamples to the n^(2+ε) target in [X,2X] is at most this large, for every fixed length. This improves the earlier length-dependent union bound at large k. It does not rule out a single exceptional progression or prove the all-start upper bound.

Proof. Powerful d have the form a²b³ with squarefree b, so there are O(sqrt T) up to T and their reciprocal tail beyond U is O(U^(-1/2)). Thus starts having any individual B₂(n+i)>sqrt X account for O_k(X^(3/4)). For the other starts, if the product exceeds sqrt X, multiply the whole factors in marked order until crossing sqrt X and stop. This produces t≤k marked powerful divisors d_i with P=∏d_i in (sqrt X,X]. There is no requirement to split a large prime power.

The simultaneous congruences n+i=0 mod d_i either have no solution or occupy one class modulo L=lcm(d_i). For any compatible tuple, gcd(d_i,d_j) divides |i−j|. Prime by prime this implies P/L≤∏_(i<j)|i−j|, a constant only depending on k; for example, order the valuations and pair each nonmaximal one with a maximal one. Also L≤P≤X. Therefore each tuple has at most X/L+1 ≪_k X/P starts in the interval. Sum over powers of two: for fixed j_i with 2^(j_i)≤d_i<2^(j_i+1), the sum of 1/P is O_k(2^(-Σj_i/2)) by the powerful counting bound. The constraint P>sqrt X forces Σj_i>log₂(sqrt X)−t, and the number of t-tuples of nonnegative j_i of sum j is binomial(j+t−1,t−1). The resulting geometric tail is O_k(X^(-1/4)(1+log X)^(k−1)). This proves the bound. To cover C(n)>sqrt X repeat with threshold sqrt X divided by the bounded conversion factor; the CRT load is still no larger than X.

The linked Foundation-0 upper-bound route explicitly uses FCAbc; this complementary estimate counts exceptional starts without that input. The key is keeping the first crossing of the marked product and its CRT modulus, rather than using the size of one unmarked term.
