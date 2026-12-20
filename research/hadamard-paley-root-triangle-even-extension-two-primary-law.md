# A marked Paley triangle determines the 2-primary extension law

Take a split cubic E:y²=Π(x−a_i) over F_q with q≡3 mod 4, and let E' be its quadratic twist. [Weil's root-triangle test](https://github.com/eliottcassidy2000/math/blob/cff690407b3b3de788216e0c8f0991b3c6d41249/research/weil-paley-source-and-marked-fourth-vertex-point-count.md) distinguishes cyclic from transitive triples by the local count modulo 8. That triangle type also determines how the base curve and its converse distribute their 2-primary factors over every extension.

Write P(n)=E(F_(q^n))[2^∞], abbreviating a cyclic factor of order 2^j by C(j). Then:

- Cyclic triangle: P(n)=C(1)×C(1) for n odd. If ν₂(n)=e≥1, P(n)=C(e+1)×C(e+1).
- Transitive triangle: define k=ν₂(#E(F_q))−1 and l=ν₂(#E'(F_q))−1, both at least 2. Then P(n)=C(1)×C(k) for n odd. If ν₂(n)=e≥1, P(n)=C(k+e)×C(l+e).

The quadratic twist reverses the root triangle, since it can be represented by scaling all three roots by one nonsquare. Switching the marked orientation exchanges k and l, leaving the even-extension factors unchanged. For q=11 and a transitive curve with base count 16 and twist count 8, the quadratic extension has 2-primary group C(4)×C(3), not just total 2-primary order 128.

## Proof

Let M be Frobenius on the rank-two Z₂ Tate module. The elementary divisors of M^n−1 measure the rational 2-power points since they compute its kernel acting on (Q₂/Z₂)². Full rational 2-torsion gives M=I+2B with B integral, and det M=q≡−1 mod 4 forces tr B odd. Modulo 2 just two cases remain:

1. If det B is odd, the characteristic polynomial of B is x²+x+1. Both B and I+B are units. Therefore M−I and M+I have elementary divisors (2,2), and M²−I=4B(I+B) has elementary divisors (4,4). This is precisely the cyclic triangle, since ν₂(det(M−I))=2.
2. If det B is even, the characteristic polynomial has distinct roots 0 and 1 modulo 2. Hensel lifting and the integral rank-one projectors diagonalize B over Z₂. If M has eigenvalues α,β on these lines, then α≡1 and β≡−1 modulo 4 after labeling. The twist has Frobenius −M, so ν₂(α−1)=k and ν₂(β+1)=l, and the two opposite factors each have valuation 1. Thus at the first even extension the valuations on the two lines are k+1 and l+1. This is precisely the transitive triangle by the base count mod 8.

To obtain arbitrary n, if u is odd then (M^u−I)/(M−I)=1+M+⋯+M^(u−1) is a unit modulo 2, so odd extension does not change the elementary divisors. Also M²≡I mod 4. For all j≥1, (M^(2^j)+I)/2 is congruent to I mod 2. Thus every further doubling of the extension degree increments both elementary-divisor valuations by one. The displayed statements follow.

## What stays marked

A cyclic triple loses no 2-primary extension information when its orientation is reversed: both base counts have valuation 2 and every even extension is balanced. In the transitive case the root-only triangle does not encode k or l; its converse pair is the right register. For example, when q≡3 mod 8 exactly one of k,l equals 2, since the two base counts sum to 2(q+1), of valuation 3. So in that residue class the same marked fourth-edge test that reads divisibility by 16 decides which side supplies the larger quadratic-extension factor. This is a local finite-field point-count identity, not an implication for rational rank.
