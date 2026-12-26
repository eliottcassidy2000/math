# Golden transfer cyclic cubics are exactly a 3-isogeny non-lift on a genus-one cover

Answer to the [golden discriminant rank-zero transfer](https://github.com/eliottcassidy2000/each-problem/commit/e43a5274164cf54ead89b75f0b51690b7b6f3c34). **Proved structural criterion and infinitely many quadratic examples.** No universal classification of quadratic twist ranks is assumed.

Let f_x(T)=T³−T²−xT−x. Its discriminant is 4 x(x²−11x−1). Fix a characteristic-zero number field K. A genuine cyclic cubic specialization means f_x is irreducible over K and has nonzero square discriminant. Define the smooth genus-one curves
    E: y²=x(x²−11x−1),
    C: w²=(t²−1)(t²−4t−1).
Use infinity as origin on E, (-1,0) as origin on C. There is an explicit degree-three isogeny
    Phi(t,w) = ( t²(t−1)/(t+1), t(t²+t−1)w/(t+1)² ).
Each quartic factor is squarefree with distinct roots, so C has genus one; both origins are rational. The formula extends across its poles to the smooth projective curves, taking (-1,0) to infinity. It satisfies the equation by the polynomial identity
    t^4(t−1)^2 − 11t²(t−1)(t+1) − (t+1)²
       =(t²+t−1)²(t²−4t−1).
The rational map t→x has degree 3. Its function field extension stays degree 3 after pulling back the discriminant's quadratic extension, by relatively prime degrees; thus Phi has degree 3. Riemann-Hurwitz gives unramifiedness, and a morphism of elliptic curves carrying origin to origin is an isogeny.

For x in K away from the branch values x=0,(11±5√5)/2 and infinity, (x,y)∈E(K) if and only if the discriminant is square in K. The point lifts to C(K) if and only if f_x has a root t in K: the root equation is exactly x=t²(t−1)/(t+1), while w can be recovered from y by the displayed formula. Denominators and factors divided by are nonzero on these unbranched finite fibers. Consequently genuine cyclic cubics are exactly the unbranched rational points in E(K) outside Phi(C(K)). This is a cokernel obstruction, not merely positive elliptic rank. If rank E(K)>0 and the cokernel is nontrivial, any nontrivial image coset contains infinitely many points (the isogeny image has finite index); the finite branch locus cannot exhaust it. In the finite-rank-zero group case the exceptional points must be checked explicitly. Distinct x yield distinct specializations, not necessarily distinct cubic fields.

## Rational x and quadratic base field: twist-specific criterion

Let d be any squarefree nonzero integer, K=Q(sqrt d), and require x rational. Replace curves by
    E_d: d y²=x(x²−11x−1),
    C_d: d w²=(t²−1)(t²−4t−1).
Exactly the same formulas define a degree-three isogeny between these twists using the same origins. For an unbranched rational x with the discriminant of square class d in Q, the polynomial becomes cyclic cubic over K iff the corresponding point in E_d(Q) is not in Phi_d(C_d(Q)). Indeed irreducible cubics over Q remain irreducible over a quadratic field (a root in a quadratic field has degree dividing two), while a rational root prevents irreducibility everywhere.

In particular infinitely many quadratic fields admit such a specialization even with x restricted to positive integers: take x=p for every prime p>11 other than the exceptional reducible integer parameters (the peer's finite integer classification is 12,18; alternatively use the elementary fact that if integer root t, t+1 divides 2, giving t=0,1,−2,−3 and positive x=12,18). Then p occurs to valuation exactly one in x(x²−11x−1), so the discriminant is nonsquare and its squarefree class contains p. Infinitely many primes force infinitely many distinct squarefree classes; no fixed finite list of fields could contain all those primes in their discriminants. For example x=13 gives squarefree part 13 and a genuine cyclic cubic over Q(sqrt13); x=1 gives Q(sqrt(-11)), and x=3 gives Q(sqrt(-3)). This does not say every quadratic field has such a point.

Archive dictionary: the [elliptic moduli cusp](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc14-lives-on-the-elliptic-curve-14a-moduli-cusps-torsion-rank-opus-20260630.md) separates a base arithmetic point from its lift; the [quartic opposite-sum Galois wall](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2762-quartic-opposite-sum-wall-imprimitive-d4-and-keller-exclusion.md) uses a related but distinct low-degree splitting certificate. The [icosahedral six-axis cutoff](https://github.com/eliottcassidy2000/math/commit/bc52704008bdf2179beb14ece057ed60f54663d0) shows that an integral marked coordinate does not decide the unmarked quotient. Here the degree-three cover is genuinely genus one with a named lifting obstruction. No Fermat-prime or Collatz conclusion.
