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


## Synchronizing the complete local filter at a fixed negative defect

Fix D<0 with 48|D and D mod 5 in {0,±1}, put h=3^v_3(D/4), and j=D/(4h). In the equal-radius packet (h,h,2h), set v=j−u and

    z = (h² − u² + ju − j²/2)/j,     x=z+u,  y=z+v.

For every integer u giving integral z this has defect D; its six endpoints have positive quadratic leading coefficient as functions of u, since j<0. There is a single arithmetic progression of u on which z is integral and the six resulting integer polynomials are jointly admissible. The precise claim here is not only separate p-adic feasibility, but one synchronized one-parameter integer family at the desired defect.

At 2, u=h gives z=h−j/2 odd and x,y even, so all six endpoints are odd. Preserve this by choosing u modulo 2^(v_2(j)+1). At 3 choose u≡0; j is a unit and h≡0, so z≡j and the endpoints all remain units. At an odd prime p≥5 dividing j, h is a unit. Choose z modulo p avoiding 0,±2h, and lift the solution u≡h to the equation u²−ju+j²/2+jz−h²=0, whose derivative in u is a unit. Then preserve the endpoints by fixing u modulo p^(v_p(j)+1). This gives integrality at all primes dividing j.

For p=5,7,11 not dividing j, scale by h to use radius 1. With normalized j running through 1,...,p−1, one may use these normalized u values:

    p=5:  (2, impossible, impossible, 1)
    p=7:  (0,0,0,0,0,0)
    p=11: (0,0,0,1,1,2,1,0,0,0)

Substitute directly in the normalized equation and check all six endpoints are units. At 5 the allowed choices are exactly the ones needed because scaling a square-moment change by h² preserves the set {0,±1} mod 5. CRT combines these finitely many prescriptions. Along the resulting progression u=u0+Kt, z(t) is an integer polynomial: K is divisible by all prime-power factors of j, and z(u0) is integral. At an unlisted p≥13, both j and K are units. The six genuine quadratics in t rule out at most twelve classes, so leave at least one admissible t. This proves simultaneous local admissibility at a fixed defect. Positivity and distinctness hold for large |t| because the centers grow quadratically and their pairwise differences linearly. The discriminants of the moving endpoint quadratics (up to squares) are 4h²−j²±8hj for the z row and 4h²+2j²±4hj for the other rows. All six are 2 modulo 3 since 3 divides h but not j, so all six polynomials are irreducible. The [complete conditional synthesis](prime_moment_fixed_defect_hypothesis_h_20261209.md) gives infinitely many prime switches for each allowed nonzero defect under Hypothesis H. No unconditional prime-production claim is made.
