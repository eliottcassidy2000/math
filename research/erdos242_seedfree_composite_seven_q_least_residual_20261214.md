# A seed-free 7q least-residual family with three reused rows

[Hadamard's conditional 5q construction](https://github.com/eliottcassidy2000/math/commit/502665e26d94e662507367c08d95e282619b3617) repairs an old prime coordinate rather than deleting it. The same approach reaches **7q**, even though q switches to 1 modulo 4 and the lower shared row is the composite residual 3q. This is about the [two-exit fixed-row criterion](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb): for a residual a≡3 mod 4, with X=(p+a)/4, the signed divisor quotient set of X must hit −1 or −p (equivalently −p⁻¹ for the latter).

**Theorem (conditional on Dickson).** Let q>1000 satisfy q≡77 mod 80, and suppose q, A=(3q+1)/8, B=(q+7)/4 are prime. Infinitely many prime inputs p≡1 mod 840 have least positive successful residual 7q. There are infinitely many such q under a separate invocation of Dickson. Without assuming that first invocation, q=1117, A=419, B=281 give the fixed least residual **7819** conditionally. This proves no unconditional statement about infinitely many such inputs and makes no claim about unrestricted Erdős–Straus.

## Prescribe the shared coordinate

Put m=7q and b=3q+20. Let L be the lcm of 840, m+1, 3q+1, 4q−1, and all a(a+1) for lower positive residuals a<m, a≡3 mod 4, except a=3q and a=4q−1. Since q≡1 mod 4, those are the only omitted terms that would introduce q. In particular q∤L. Use P=1+Ln and choose n modulo q² so that P≡−20 mod q and v_q(P+b)=1. Exactly one of the q lifts is forbidden. Then P≡−20 mod m since P≡1≡−20 mod 7.

## Keep each lower row closed

- **Ordinary a outside {3q,b,4q−1}:** Require T_a=(P+a)/(a+1) prime. The denominator factors as ((a+1)/4)T_a. Every prime factor of (a+1)/4 has Jacobi symbol +1 at a (the [neutral phase reciprocity argument](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9)); T_a≡P≡1 mod a. Both exits are therefore closed.
- **Lower residual a=3q:** Require T_a=(P+a)/(a+1) prime and retain 2A=(a+1)/4. Here P≡−20 mod a, since it is 1 mod 3, and T_a≡−20 mod a. Jacobi(T_a/a)=−1: its factor modulo 3 is 1, and (−20/q)=(5/q)=−1 by q≡17 mod 20. The fixed ratio set S of 2A consists of products of {1,2,1/2} and {1,8,1/8}, since A≡1/8 mod a. All its elements are Jacobi-positive. The whole ratio set is S times {1,T_a,T_a⁻¹}. A hit on −1 would require 20 or 1/20 in S; a hit on −P=20 belongs to the positive layer and requires 20 in S. Both fail: these rational numbers are not in S, and clearing the displayed powers of two introduces no accidental congruence for a>3000.
- **Forced-q row b=3q+20:** Require T_b=(P+b)/(q(b+1)) prime and **retain q**, as well as 3B=(b+1)/4. Here T_b≡q⁻¹ mod b and (q/b)=(b/q)=(20/q)=−1. The fixed ratio set S of 3B is given by products of {1,3,1/3} and {1,12,1/12}, because B≡1/12 mod b. It is Jacobi-positive. Thus the full quotient set is S times q^j for −2≤j≤2. Both exits ask for −1 since P≡1 mod b, and only j=±1 can hit it. This would require −q=20/3 in the symmetric set S. Clearing denominators shows there is no such congruence for b>3000.
- **At a=4q−1:** Require X=(P+a)/4 itself prime. It is q mod a, with Jacobi symbol +1 since q≡1 mod 4 and a≡−1 mod q. Again P≡1 mod a and both exits fail.

All required cofactor forms are integral on the specified progression (for T_b this uses the removed q). For a testing prime other than q one can take n≡0 modulo it while respecting n modulo q²; the relevant values in its local ring are 1, 1/q, or q, hence units. At q an ordinary numerator can vanish only at a≡20 mod q. The only eligible lower row there is b, where we removed q and fixed its valuation to one. The input P, the 3q-row factor, and the 4q−1-row factor are also units at q. The forms have distinct roots as functions of P. Thus Dickson applies to the whole finite collection.

At the target residual m, F=(7q+1)/4 divides (P+m)/4, and 5|F. The ratio 5/F≡20≡−P mod m supplies the second exit. This proves that m is the *least* successful residual, not just that its row passes.

## First-stage prime parameters and the transfer

The first-stage forms are
```
q = 77+80t,    A = 29+30t,    B = 21+20t .
```
At 2 all are odd; at 3 take t≡1; at 5 none vanishes. Each larger prime excludes at most three residue classes. The distinct forms are admissible, so Dickson gives infinitely many parameter values. At t=13 the three values are 1117,419,281, all prime by trial division.

The mechanism is to keep the shared prime both in the integer factorization and in the signed quotient register, and to retain the two possible exit targets on the composite 3q row. The reason the proof changes from 5q is the switch in parity of q’s generator projection, not just numerical rescaling. The archive inputs were the [quartic-knot change of branch](https://github.com/eliottcassidy2000/math/commit/16d0a694013907c9ac3bf78c7f328b1e63951451), the [actual Tate defect of two overlapping lattices](https://github.com/eliottcassidy2000/math/commit/34d1370220687984231554f2d2ba8820b3e126b9), and the [two-step carousel mask inside one norm band](https://github.com/eliottcassidy2000/math/commit/a89384bab4170b602197b9cf06cb34cc3e05b9ce).
