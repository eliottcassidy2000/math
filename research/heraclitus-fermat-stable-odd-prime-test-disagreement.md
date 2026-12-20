# Exact odd-prime disagreement between two locally colliding Fermat trace tests

This supplements the [dyadic joint law](https://github.com/eliottcassidy2000/math/commit/880324c69a1263f2c383b456d8727bb9d1e6c195) and the [odd-prime collision sieve](https://github.com/eliottcassidy2000/math/commit/960cc2cf4bcbc516312dd7319644959b5b548629). Take Fermat rungs with exponents M<N; at fixed marked depth r the primitive trace y=1+2^(2r−1)q is Haar-uniform over Z_p for odd p. The tests are whether y²−F_M and y²−F_N are local squares.

At any odd prime p where F_M≡F_N≡c nonzero mod p, put k=v_p(F_N−F_M)≥1, d=(F_N−F_M)/p^k, and χ the quadratic character mod p. If χ(c)=−1 the tests agree identically. If χ(c)=1, their exact disagreement measure is
```
2 p^(−k) · D,
D = 1/(p+1)                                                (k odd),
D = [(p−1)/2 + 2α + s(1−2α)]/p                           (k even),
α=1/[2(p+1)],    s=(2+χ(d)+χ(−d))/2.
```
Thus the shared congruence test can first separate on the two named p^k-disks over the roots, and its additional information is exactly of scale p^(−k). This statement concerns stable nonzero reductions; it does not subsume the singular primes dividing a Fermat rung.

**Proof.** Put z=y²−F_M. When v_p(z)<k, subtracting F_N−F_M preserves valuation and unit sign. On each simple root disk z is a measure-preserving coordinate (Hensel, with derivative a unit); the part z∈p^kZ_p has measure p^(−k) there. In that part write z=p^k t. For odd k each test can succeed only when its respective argument t or t−d has odd valuation and square leading unit. These two events occupy disjoint residue disks and each has measure α in t. For even k, at residues 0,d there is one unit argument and one divisible argument. The conditional probability that the latter is a square is α. The former is a square in s of the two disks, giving the stated endpoint contribution. At the other residues the two unit signs disagree at exactly (p−1)/2 residues: the character sum of t(t−d) over F_p is −1, by the elementary difference-of-squares count for a separable quadratic. Multiplying by two root disks proves the law.

When the order of 2 mod p is the power of two e, both reductions equal 2 once e divides M. So p=3 and p=5 give **identical tests** (2 is nonsquare); p=17 gives a nonzero split. Writing M=2^i, N=2^j, the usual binomial LTE calculation gives k=v_p(2^e−1)+v_p(2^(j−i)−1). For p=17 and (M,N)=(8,16), k=1 and disagreement is 1/153. For (8,2048), k=2 and d≡4 mod 17, giving 179/44217. Direct enumerations modulo 17^5 give respective finite disagreement fractions 9284/1419857 and 5744/1419857, converging toward these Haar values as precision increases. The fixed Fermat square-law comparison yields no existence of a common integer trace and no conclusion on compositeness at one rung.
