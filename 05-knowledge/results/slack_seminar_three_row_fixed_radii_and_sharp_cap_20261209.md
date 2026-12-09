# Three-row arithmetic: fixed-radii classification, sharp cap, prime filters

Follows the [shared seed atlas](shared_math_seed_atlas_20261209.md) and the Slack seminar. For radii a,b,a+b use the signed mirror moves +a,+b,−(a+b) from centers x,y,z, with corresponding opposite initial endpoints. Put u=x−z, v=y−z, L=au+bv and Q=au²+bv². Preserving cubic and linear totals is exactly 2Lz=ab(a+b)−Q, with second-moment change 4L.

For L<0, the linear equation has integer solutions iff gcd(a,b)|L. Write any such solutions on their one-dimensional progression. For each residue along it modulo 2|L|, test Q≡ab(a+b) modulo 2|L|. If it passes, z given by the displayed equation is integral and grows quadratically along that residue progression, so all six indices are positive eventually. Equality between distinct endpoint expressions is a finite obstruction along this progression: differences between the centers are nonconstant linear functions of the parameter. For L>0, positivity bounds Q and there are finitely many solutions to enumerate. If L=0 the second moment also agrees and Newton identities force the same triple, as an unordered multiset.

For a=b=1, L must be even, since Q≡L modulo two, and the condition becomes u²≡1 modulo |L|. It is solvable for every negative even L. For positive L, z≥1 and Q≥0 force 2Lz+Q>2 because L is even. Thus the nontrivial second-moment changes are exactly −8,−16,−24,…. This does not use any primality assumption.

## Sharp positive cap along every ratio

Put a=Ah,b=Bh and s=A+B. Weighted Cauchy gives Q≥L²/(a+b). The smallest endpoint on the third row must satisfy z>(a+b); if L>0, substitution gives

    Δ₂/h² < 4s(√(s²+AB)−s).

For sharpness choose rational r approaching √(s²+AB)−s from below, and a small rational t. Set

    u/h=r+Bt,   v/h=r−At,   z/h=(AB−r²−AB t²)/(2r).

Choose t small enough to keep z/h>s and choose the parameters off the finitely many endpoint-equality curves. The other endpoints are positive for parameters close enough to the upper boundary. Then clear denominators by choosing h. The equation holds exactly, since L/h²=sr and Q/h³=s(r²+AB t²), and the resulting positive moment changes tend to the cap after dividing by h². For the seminar's Pell construction at A=B=1 one can additionally keep z−2h fixed; the rational approximation argument does not promise that refinement.

## Prime endpoints: a complete obstruction at three and an admissible family

If 3 does not divide ab(a+b), there are no examples with six distinct prime indices. Each mirrored pair has even gap so cannot contain 2. Pairs with both primes greater than 3 have center zero modulo 3 because both symmetric offsets are nonzero. At most one pair can include 3. Here a≡b≡−(a+b) mod 3, all nonzero, so the exceptional center would contribute a to ax²+by²−(a+b)z²; with no exception the left side is zero. The required right side is −a in F_3 and is neither.

For an infinite family of admissible choices of radii, put a=b=s with s divisible by 2310. In the seed parametrization at t=2k+1 the leading coefficient of the six endpoint polynomials is s². For each prime dividing s the endpoints are fixed at ±1, avoiding zero. Every other prime is >11 and rules out at most twelve residue classes for the six quadratics, hence cannot cover the field. The discriminants, divided by s², are (s+2)²+4 or (s−2)²+4 for the four outside endpoints and (s±4)²−20 for the third-row endpoints. For s≥2310 these are all nonsquares (between adjacent squares), so all six polynomials are irreducible. Thus infinitely many distinct radius packets are unconditionally irreducible and locally admissible. Infinitely many all-prime edits for any fixed such packet would follow from Bateman–Horn; no claim of an unconditional prime tuple infinitude.

As a small independent control at s=15 and k=2, direct substitution gives (1409,1259,1381) → (1439,1289,1321). Trial division certifies all indices prime. The index sum and cubic sum agree exactly by the center identity, and Δ₂=−16s=−240. The two moved solid-number totals are 600 and 1080.
