# A seed-free 9q least-residual family repairs two forced-q rows together

Following [Hadamard’s 5q construction](https://github.com/eliottcassidy2000/math/commit/502665e26d94e662507367c08d95e282619b3617) and the [7q construction](https://github.com/eliottcassidy2000/math/commit/c099030db329a042e2a936911a3bba6bad47f2a1), there is a **9q** family with **two** nonneutral lower rows absorbing q. One CRT lift can repair both, but it must avoid two different bad residues modulo q². This uses the same [fixed-row two-exit rule](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb).

**Theorem, conditional on Dickson.** Let q>10,000, q≡1315 mod 3168 (equivalently q≡3 mod 32, 39 mod 44, and 1 mod 9). Suppose all five of
```
q, A=(q+1)/4, C=(5q+1)/48, B=(q+45)/16, E=(q+9)/4
```
are prime. Then infinitely many prime inputs p≡1 mod 840 have least positive successful residual 9q. A separate Dickson invocation supplies infinitely many such q. Independently of that invocation, q=568387 with (A,C,B,E)=(142097,59207,35527,142099) meets the parameter conditions by trial division; thus the fixed residual **5,115,483** follows conditionally.

## CRT admissibility despite the reused coordinate

Let m=9q, b=q+44, c=5q+44. Form L as the lcm of 2520, m+1, q+1, 5q+1, 4q−1, 8q−1, and all a(a+1) for a<m with a≡3 mod 4, excluding a=q,5q,4q−1,8q−1. Then q∤L, because these four are all lower rows in which either a or a+1 is a multiple of q. Start with P=1+Ln, choose n modulo q² so P≡−44 mod q, and avoid the two lifts at which P+b or P+c has q-valuation at least two. The excluded lifts are distinct since c−b=4q. Then both valuations equal one. Since P is 1 mod 9, it is −44 mod m.

For ordinary lower rows other than q,5q,b,c,4q−1,8q−1, require T_a=(P+a)/(a+1) prime. With the fixed block (a+1)/4 Jacobi-positive at a, T_a and P both 1 mod a give neither −1 nor −P. At 4q−1 and 8q−1 require X=(P+a)/4 itself prime. The residue is respectively q or 2q; both are Jacobi-positive at the corresponding residual by reciprocity, including (2/(8q−1))=1. P≡1 on both rows.

At q and 5q require T_a=(P+a)/(a+1) prime. Both P and T_a are −44 mod a, using P≡1 mod 5 also for 5q. In each case −44 is Jacobi-negative: (11/q)=−(q/11)=1 since q≡6 mod 11, and −44≡1 mod 5. The fixed blocks A and 12C are Jacobi-positive. Their ratio sets S are supported on powers of 2 at q, and powers of 2 and 3 at 5q: A≡1/4 mod q and C≡1/48 mod 5q. The two exits reduce to testing 44 in S. This is impossible because 44 has prime factor 11; with the literal fixed block sizes, clearing denominators bounds the nonzero cross differences below the respective modulus.

At b and c require T_a=(P+a)/(q(a+1)) prime, **keeping the removed q** in the denominator factorization. Their respective fixed blocks (a+1)/4 are 4B and 5E. The input P is 1 mod a, T_a is q⁻¹ mod a, and (q/a)=−(44/q)=−1. The divisor quotient is S times q^j for \(-2≤j≤2\); both exits are the antipode and only j=±1 might hit it. At b this would require −q=44 in S, whose listed rational representatives are supported on 2 (B≡1/16). At c it would require −q=44/5 in S, whose representatives are supported on 2 and 5 (E≡1/20 since 5(q+9)≡1 mod c). Again the factor 11 rules out equality and the fixed bounded denominators rule out accidental congruence.

For each prime ℓ≠q, take n≡0 mod ℓ while keeping its chosen q² phase: the input and all prime cofactors then take local unit values 1, 1/q, q, or 2q. At q, the only lower a≡44 mod q with a≡3 mod 4 are b and c, precisely the two forced coordinates just removed. The forms at q,5q,4q−1,8q−1 are also units at q. Each form has a different rational root as a function of P. Thus the input/cofactor tuple is admissible, and all lower rows fail simultaneously by Dickson.

At m, F=(9q+1)/4 divides (P+m)/4 and 11|F. The ratio 11/F is 44 modulo m, equal to −P. This opens the translated exit.

## Parameter admissibility

With q=1315+3168t the five forms are
```
1315+3168t, 329+792t, 137+330t, 85+198t, 331+792t .
```
All are odd. At 3 only the third form varies, with nonzero constant (the slope 330 vanishes mod 3), and all constants are units. At 11 all slopes vanish and all constants are units. At 5 choose q≡2, equivalently t≡4 mod 5; all five forms are nonzero. Every other prime has at most five excluded residue classes and is larger than five. The forms have distinct roots, so Dickson supplies the parameters. The extra 3 in the denominator of C is essential: without taking it out, the first-stage tuple is inadmissible modulo 3.
