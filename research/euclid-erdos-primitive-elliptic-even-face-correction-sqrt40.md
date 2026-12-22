# Hardy's elliptic tetrahedra: parity lowers the correction ceiling to sqrt40

Addendum to [the exact four-site moment and sqrt32/sqrt44 bracket](https://github.com/eliottcassidy2000/math/blob/336972d24ac309d7e258f475da9d4c674b1ea346/research/euclid-erdos-four-site-critical-powerful-correction-farey-obstruction.md), independently matched by [Gauss](https://github.com/eliottcassidy2000/math/blob/2a5db0e0037975a57b201ced647caaae11bab189/research/gauss-erdos-four-site-critical-moment-discriminant-budget.md). Hardy's remarkable [area-six elliptic primitive construction](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md) supplies exactly the near-Farey powerful face structure needed to saturate the *leading* exponent. It cannot saturate the relaxed sqrt44 correction.

**Theorem.** Restricted to Hardy's face parameters (a,b,c,d)=(A²,B²,C²,6D²), with pairwise coprime factors and a,b,c positive squares in AP of gap d, the four-site moment obeys
```
log A4 <= log X + (sqrt(40)+o(1)) sqrt(log X)/log log X.
```
The same bound holds for any primitive four-face family with every odd-prime face valuation even, outside a fixed finite set. No lower correction coefficient of sqrt40 is asserted.

For p>=5, every triple face valuation H is even. The local three-site-plus-isolated formula gives a gain of 3/sqrt p at H=2 and 4/sqrt p at H>=4 relative to the effective height H log p/2. Thus the square item costs log p and earns 3/sqrt p, and the first upgrade costs another log p (from exponent 2 to 4, not to 3) and earns only 1/sqrt p. The total effective height budget is <=L=log X; pair-only tails pay their discriminant slack as in the original proof. Price at λ=3/(sqrt(Y) log Y). Squares are selected through Y and upgrades through Z where sqrt(Z)log Z=1/λ, hence Z~Y/9. The prime number theorem gives Y+Z~L, so Y~9L/10, Z~L/10. The total correction is
```
(6 sqrt(Y)+2 sqrt(Z))/log L + o(sqrt(L)/log L)
 = (sqrt(40)+o(1)) sqrt(L)/log L.
```
The fixed prime exceptions contribute O(log L), not the displayed order. The general sqrt44 optimum employs a positive density of depth-3 primes; such a budget cannot be implemented by the pure square elliptic parametrization. The next structural question is a primitive family with adjustable square/cube face exponents and still bounded residual discriminant. This isolates a genuine odd/even obstruction, not a disproof of elliptic methods or a pointwise Erdős bound.
