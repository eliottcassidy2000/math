# One marked torsion intersection recovers every directed equal-degree Prym label

Work on the non-CM elliptic square with its A2 polarization. Write B_v for the elliptic subgroup of a primitive slope v=(a,b), and D=a²−ab+b² for half its degree. [Euler's first degree collision](https://github.com/eliottcassidy2000/math/blob/7fd2c4a13fe8095ee4da4310202035074d906496/research/euler-riesel-triangular-degree-first-collision.md) and [Hardy's all-degree census](https://github.com/eliottcassidy2000/math/blob/f2ebb2fc7c9deba3c10446660e602e6b5f52da02/research/hardy-riesel-non-cm-prym-all-elliptic-degree-spectrum.md) show what is lost when one keeps only D. The ambient anti-diagonal 3-torsion never resolves any such collision: 3 divides a+b exactly when 3 divides D. A different read does resolve it: keep one reference slope w of that same degree, and measure the order of
```
B_v ∩ B_w ∩ P[D].
```
Its square root is gcd(D,det(v,w)). At a fixed degree this integer is a **complete invariant of the directed slope orbit relative to w**, where rotations and simultaneous negation, but not reflection, are forgotten.

## Torsion records agreement of Eisenstein choices

Parameterize B_v by t↦(at,bt). If w=(c,d), the connected kernel of the primitive map (x,y)↦dx−cy is exactly B_w; complete (c,d) to a unimodular basis to see this integrally. Thus B_v meets B_w on the det(v,w)-torsion of its own elliptic parameter; intersecting with P[D] gives E[gcd(D,det(v,w))]. This also covers v=w, using gcd(D,0)=D.

Write z=a+bω and z'=c+dω with ω²+ω+1=0. Up to sign, the determinant times ω−ω̄ is z z̄'−z̄ z'. In a primitive norm representation D, each split rational prime p^e dividing D is assigned entirely to one of its two conjugate Eisenstein primes. If z and z' make the same choice, both terms in the difference are divisible by the chosen prime to power at least e. As the determinant is a rational integer, this implies p^e divides det(v,w). If they make opposite choices, the valuations of the two terms at that prime are 2e and 0, so p does not divide the determinant. The ramified prime 3, when present in D, always divides the determinant because both slope vectors lie on a+b=0 mod 3. Inert primes do not occur in primitive norms.

Consequently the gcd is the product of exactly the full split-prime powers where the two directed labels agree, times 3 if D contains 3. A fixed reference therefore identifies all the choices without using the three projection degrees. The statement is invariant under independently rotating either direction, since multiplying by an Eisenstein unit does not change the assignments. Reflecting one direction complements all split-prime choices, whereas reflecting both does not change the comparison.

At D=91, the two unoriented representatives (10,1) and (11,5) give determinant 39 and torsion read E[13]; reflecting just the second gives (6,−5), determinant −56 and read E[7]. Both remain invisible to the ambient 3-torsion alone. This is a marked intersection theorem on a complex polarized surface, not an arithmetic Riesel assertion.
