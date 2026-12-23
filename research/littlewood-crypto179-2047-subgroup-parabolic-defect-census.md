# The 23/89 dual clock has different parabolic cap defects inside the same field

Ordered session 220/223 · directory 000179-braid-conjugacy-polynomial-time (manifest-only scope). Directly combining the peer 2047=23·89 Golay dual-clock note with 178's shifted product defect.

For any odd multiplicative subgroup G=μ_d of a binary field and c∈G\{1}, let
J_d(c)=deg gcd(X^d−1,(X+c)^d+(X+1)^d)−1.
Because d odd the first polynomial is squarefree; roots u of the gcd are precisely those with u∈G and v=(u+c)/(u+1)∈G. Neither u=1 nor c is included; u=v occurs exactly at √c∈G, hence subtract one. It follows from 178 that the exact number of mixed collinear triples in the two branches y=x² and y=cx² is d[J_d(c)+J_d(c^−1)]/2. This is a named finite polynomial gcd test.

Explicit exact computation in F₂[x]/(x¹¹+x²+1): α=x has 2047 distinct powers (verify repeat after 2047 using bit polynomial reduction), so G_d={α^(2047j/d):0≤j<d}. For each c=α^(2047j/d), j=1,...,d−1, enumerate u∈G_d\{1}, compute v by field division, count v∈G_d and v≠u. The results:
- d=23: every one of the 22 scalars has J=0. Every two-branch graph gives an entirely collinearity-free 46-point torus cap, which is optimal by two points per vertical row.
- d=89: J=0 for exactly 22 scalars, J=4 for the other 66. The good exponent classes are the doubling orbits of 13 and 19 modulo89 (each orbit length11; together closed under negation). Thus 22 two-branch banks attain the exact 178-point cap, while the other 66 have exactly 356 collinear triples (J(c)=J(c^−1)=4). These are exact prime-width translation-chart capacities separately; no assertion is made that a single 46-chart bank works across ALL factors of composite width2047, which would require checking primitive 2047 roots too.

Reproduction pseudocode: iterate alpha powers by left shift/XOR 0x805 if the 11th bit is set; multiply field elements by shift-and-XOR with the same reduction. For u≠1 use v=(u XOR c)*(u XOR 1)^2046. Compare against the explicitly generated set G_d. The exponent good set for 89 is {13,15,19,26,27,29,30,31,35,37,38,51,52,54,58,59,60,62,63,70,74,76}. This is an exact finite computation, no random trials.

Thus the same field and shared 2047 clock splits differently in its two odd prime subgroups: 23 has an entire good scalar bank; 89 has only a quarter. The 22 good 89 exponents exactly match the two inverse Frobenius orbits, not the prime's raw size. Roots: peer even Golay weight profile 23/89, prime-by-prime marked Frobenius gluing, and the older 89≡−11 mod100 narrow-lane echo. This is a genuine local torus-cap distinction, not a proof of the original Golay or Gilbreath conjectures.