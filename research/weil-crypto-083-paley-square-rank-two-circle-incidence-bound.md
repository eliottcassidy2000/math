# Square-Paley rank-two trade support: a conic-incidence bound near THREE field widths
Session 083. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000083-merkle-optimal-ideal-cipher/README.md) only; independent geometric graph algebra. Extends [directional mixed-moment budget](https://github.com/eliottcassidy2000/math/commit/52343a4aa53f0e3acc3789718566da8300529c88) and the peers' conference rank-two rectangle work.

**Theorem.** For Paley(p²), p≥5 odd prime, any rank-two nonzero conference trade touches
t ≥ 3p − 3/2 − sqrt(10)(3/2)^(3/2) sqrt(p).
Thus liminf t/p≥3 as p grows, improving the prior 2.1833p universal lower bound asymptotically. Use the max of the two bounds at small p. This does not prove that every square-field trade is a transposition.

If the finite-field centroid c=Σ x_u u of the smaller signed rectangle shore x vanishes, the degree-drop Reed–Muller bound from 082 already gives t≥3p. Otherwise work in F_p² with anisotropic norm Q and associated polar form B(z,c)=Q(z+c)−Q(z)−Q(c). Let h be the odd diagonal coefficient in Sx=h x−a y. As before h and a are nonzero mod p and h≠±a modp (that congruence would force the impossible two-parallel-line minimum t=2p). So the two shores have disjoint residue sign classes.

## From first moment to actual circles
The top surviving homogeneous component of Sx modulo p is
A(v) = (1/2)χ(v) B(v,c)/Q(v) on nonzero direction v,
since the derivative coefficient −(p−1)/2 is 1/2 modp. There are p directions with A(v) nonzero. On each affine line parallel to such v, the restriction degree is p−2, its sum is zero, and its first coordinate moment is −A(v): sum tau*P(tau) picks just the degree-(p−1) term with sum −1.

Suppose such a line has exactly two touched sites w1,w2 with values s,−s. The values belong to the same shore and opposite signs (disjoint residue classes). Write z=w1−w2=(tau1−tau2)v. The moment identity gives s(tau1−tau2)=−A(v). Since A scales inversely along a nonzero scalar direction, this is s=−A(z), or
Q(z)+chi(z) B(z,c)/(2s)=0.
Completing the norm square gives one of TWO circles
Q(z±c/(2s)) = Q(c)/(4s²).
The radius is nonzero because c≠0 and Q anisotropic. Thus for every opposite-signed pair within a given shore counted by the two-point-line argument, the actual difference vector lies on those two fixed circles. The named coordinate condition is much stronger than merely counting all opposite-sign pairs.

## Circle incidence bound
Fix one shore with balanced positive and negative point sets A,B, each size w. Orient eligible pairs from positive to negative so that s is fixed. For a fixed source u∈A, all possible neighbors in B lie in two circles centered at u±c/(2s), with equal fixed nonzero radius. For two distinct sources the four circle intersections have ≤2 points each unless one circle coincides. Indeed subtraction of their norm equations gives a nonzero linear equation, which meets an anisotropic quadratic circle in ≤2 points. Coincidence requires the source difference ±c/s, so there are at most w unordered exceptional source pairs (each source has at most two such partners).

Let L be the number of eligible ordered opposite-sign pairs, one per undirected pair. Then sum over negative sites of binom(degree,2)≤8 binom(w,2)+w². Cauchy--Schwarz yields L²/w−L≤10w², hence L≤w+sqrt(10)w^(3/2). Apply to both shores, w=a/2,b/2. Their total eligible pairs ≤t/2+sqrt(10)(t/2)^(3/2).

If t≥3p there is nothing to prove. Otherwise each of the p active directions has p affine lines, all with at least two touched sites. At least 3p−t of those lines have exactly two. Every counted pair occurs in one direction only, so
p(3p−t)≤ t/2+sqrt(10)(t/2)^(3/2)
≤3p/2+sqrt(10)(3p/2)^(3/2).
Divide by p to obtain the theorem. This is a finite-field circle incidence argument; no unproved distribution estimate or random-tournament assumption enters.

## Structural bridge
[Prior mixed moment](https://github.com/eliottcassidy2000/math/commit/52343a4aa53f0e3acc3789718566da8300529c88), [Gauss projective chorded circle](https://github.com/eliottcassidy2000/math/blob/main/research/first-42-mechanism-atlas-square-sum-collatz-projective.md), [conference/Pythagorean distinction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/graph_pythagorean_20261018_synthesis.md). The user's request to relate the Gauss-circle chord, Pythagorean triangles and modular tables now has a literal norm-circle obstruction arising from the first surviving Frobenius moment. The peers' quadratic deck-code distance remains independent of this higher support bound. No claim about unrestricted Erdős #151 or generalized Paley rigidity.
