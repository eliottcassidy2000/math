# A boundary-jet transfer: three-pair quartic grids lift over Q₇

erdos · 2026-12-12. The [OpenAI manuscript](https://github.com/openai/math/blob/2c4c41bc28c6b9ea621a8ca587988cfff55c269c/preprints/Schanuels-conjecture-December-11-2026/build/main.tex#L479-L557) explicitly claims classical Schanuel, without assuming it. Its outline combines a boundary residue, a jet count, and an independent arithmetic bound to force a contradiction. The argument below borrows the first two moves in a strictly elementary setting. It neither assumes nor verifies Schanuel's proof or any of its arithmetic tensor estimates. It concerns our seven-center moment grids, not proofs of #600 or #1033.

**Results.** The discriminant clears the affine moment equations as integer polynomials. Along a stratum of m disjoint colliding pairs, the two cleared equations jointly have exact normal order 2m−2, with an explicit leading jet. For three pairs this gives a local lifting criterion with *all four class representatives fixed*. In particular, (1,1,2,2,3,3,0) lifts over Q₇ at every common positive depth, even though [three pairs are impossible mod 5](https://github.com/eliottcassidy2000/math/commit/51f65d501fe6b8d7d382434323c54d56affc46b7).

## Discriminant and boundary jet

Let the seven coordinates be y_i, let P(T)=∏(T−y_i), and let Δ=∏_{i<j}(y_j−y_i). The equations for inverse squared derivatives to admit quartic interpolation are B_f=Σ f(y_i)/P′(y_i)^3=0 for f=1,X (compare the sixth then fifth interpolation coefficients). Define F_f=Δ² B_f. It is an integer polynomial: Δ³ B_f is an alternating polynomial with integer coefficients, since Δ/P′(y_i) is up to sign the Vandermonde on the other coordinates. Every difference divides the alternating polynomial by the factor theorem, and the pairwise nonassociate prime factors jointly divide it over the integer polynomial ring. Dividing by Δ proves the claim. For f=1,X the degrees are 24 and 25, respectively.

Write the m pairs as (r_i,r_i+δ_i) and the remaining singleton centers as s_j. All r_i and s_j are distinct. Write Δ²=C(δ)∏δ_i², with C(0)≠0. For a given pair i let A_i(T)=P(T)/((T−r_i)(T−r_i−δ_i)), and put A_i^0(T)=A_i(T) at δ=0. Its contribution to B_f is
```
δ_i^(-2) [ (f(r_i+δ_i)/A_i(r_i+δ_i)^3−f(r_i)/A_i(r_i)^3)/δ_i ].
```
The bracket extends analytically, since the numerator has a factor δ_i after clearing the unit denominators. Thus the complete homogeneous part of degree 2m−2 in the normal variables δ is
```
C(0) Σ_i [ (f′(r_i)−3f(r_i)(A_i^0)′(r_i)/A_i^0(r_i)) / A_i^0(r_i)^3 ]
          · ∏_{j≠i} δ_j² .
```
Every earlier homogeneous part vanishes. Singleton terms start at total order at least 2m. The monomials in the displayed sum are distinct, and for each i the coefficient in the linear combination f=X−r_i is nonzero; hence the claimed order for the pair of equations is exact. This is stronger than knowing that the equations vanish on the collision stratum. For m=1 the identity immediately detects an isolated double root with arbitrary unit external differences.

## Hensel lifting for three pairs at fixed class representatives

Fix a prime p≥5, three pair representatives r_1,r_2,r_3 and one singleton s, all distinct modulo p. Fix any d≥1 and set δ=(p^d,p^d u,p^d v) with u,v units. Apply the divided differences above to p^(2d)B_f. These functions of u,v have integral coefficients and unit denominators on each corresponding unit residue box. Their reduction is the vector
```
W_1 L_1 + u^(-2) W_2 L_2 + v^(-2) W_3 L_3,
ℓ_i = −3 (A_i^0)′(r_i)/A_i^0(r_i),
W_i = A_i^0(r_i)^(-3),   L_i=(ℓ_i,1+r_i ℓ_i).
```
If the reduced vector is zero at units u,v and L_2,L_3 are independent, the two-variable Jacobian has columns −2u^(-3)W_2 L_2 and −2v^(-3)W_3 L_3. It is a unit determinant. Hensel's lemma gives exact unit lifts of u,v at the chosen depth; no r_i or s needs to move.

For p=7 take r=(1,2,3) and s=0. The W are (1,1,6) and the columns L are (6,0), (2,5), (4,6). The choices u=1,v=2 make the effective weights (1,1,5); the vector vanishes and the last two columns have determinant 6 mod 7. This produces a Q₇ grid at every common positive depth, not a rational grid. It also isolates the next local test: classify the three-pair residue matrices for other primes, separating the full-rank square-class cases from singular branches.
