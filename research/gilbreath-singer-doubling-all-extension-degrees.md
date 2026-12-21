# Singer doubling orbits at every extension degree

This completes the [subfield formula](https://github.com/eliottcassidy2000/math/blob/bf06d342455b3baf8bcb32cfbc950bc915681d13/research/gilbreath-singer-doubling-orbit-subfield-law.md) for the classical Singer trace-zero shore at q=2^m. Let m=3^r u with 3 not dividing u. On the shore, apart from one length-two orbit when m is even, all orbit lengths have exact 3-adic valuation r+1. For each k|u the number of orbits of length 3^(r+1) k is

```
sum_(j|k) μ(k/j) [2^(3^r j) + 1 − 2·1_(j even)] / [3^(r+1) k].
```

Proof. For a divisor d of 3m, either d|m or d=3e with e=gcd(d,m), v_3(e)=r. In the first case 2^m≡1 mod (2^d−1), so the projective fixed group of the d-th doubling iterate has order gcd(2^d−1,3), by taking a gcd with 2^(2m)+2^m+1. Its identity is not on the shore, since the trace of a nonzero base-field element is itself. If d is even, the two order-three classes are on the shore: a representative x has x^q=cx for one of the two nontrivial cube roots in F_q, so its trace is x(1+c+c²)=0. Thus the count is two if d is even and zero otherwise.

In the second case m/e is prime to 3, and the d-th fixed group is precisely the embedded F_(2^(3e))^*/F_(2^e)^*, by the same gcd and injection proof as in the earlier note. The trace restricts to the subfield trace, giving 2^e+1 fixed marked points. In these counts subtract the length-two orbit contribution 2·1_(k even). Inversion over k|u gives the displayed formula. The dichotomy of divisors shows that no other orbit types remain.

Examples:
- m=3, shore 9: one orbit of length 9.
- m=6, shore 65: lengths 2,9,18,18,18.
- m=9, shore 513: nineteen orbits of length 27.
- m=12, shore 4097: one length 2, one length 9, three length 18, 112 length 36.

These are trace-construction orbit statements, not a uniqueness theorem for all abelian planar difference sets.
