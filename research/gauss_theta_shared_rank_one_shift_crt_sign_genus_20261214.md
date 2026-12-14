# Shared rank-one shifts of theta polarization forms: an exact genus residue

[The determinant-23 theta example](https://github.com/eliottcassidy2000/math/commit/82debb16fda4451d3706f4f1e490df133dca1a71) shows that all unmarked paired Tate towers may see only the congruence genus of a polarization. What does one extra comparison anchored on a graph edge buy? The [linked Tate-chart calculation](https://github.com/eliottcassidy2000/math/commit/b6ae4ce59f286143a6513a325df22b890c6f3626) suggests requiring one common change of frame across the original chart and an edge-length perturbation.

Let M=[[a,b],[b,c]] and M′=[[a′,b′],[b′,c′]] be positive-definite symmetric integral forms. On each coefficient ring ℤ_ℓ compare (M,M+E₁₁) and (M′,M′+E₁₁) *by one* U∈GL₂(ℤ_ℓ); in the torus-quotient setting this is a link identifying the moving character lattices of the two charts. We state the result for the simultaneous monodromy forms, using the pure-uniformizer construction in the cited theta example.

**Exact rule.** The linked pairs are locally congruent at every coefficient prime if and only if c′=c, det M′=det M, and
```
b′ ≡ ± b mod ℓ^v_ℓ(c)     at every ℓ | c
```
with an independently allowed sign at each prime. Integral linked congruence instead requires *one* common sign modulo c. These conditions make explicit the orbit data still lost by gluing just one shift.

**Proof.** Subtracting the two equations for U shows UᵀE₁₁U=E₁₁, so U has first row (ε,0), with ε=±1, and second row (w,d), d a unit. The lower-right equality is c′=d²c. Since c,c′ are positive integers and this is true at every coefficient prime, their valuations agree everywhere: c′=c. Then d²=1 in every ℤ_ℓ, so d=±1. The off-diagonal requirement is b′=d(ε b+wc), equivalent to the independent local signs, and the determinant is invariant. Conversely those equations construct w∈ℤ_ℓ, and with the lower-right and off-diagonal entries fixed, determinant equality forces the last entry (the ring is a domain and c>0). The identical argument over ℤ uses integer w and only one sign. Primes not dividing c impose no off-diagonal restriction.

**A theta pair still invisible with one linked shift.** Take
```
M  = [[6,1],[1,15]],     M′ = [[7,4],[4,15]].
```
Both determinants are 89. They come from theta lengths (5,14,1) and (3,11,4). The local signs are + at 3 and − at 5; 4 is neither +1 nor −1 modulo 15. Hence even the *linked* one-shift towers agree at every coefficient prime. The unshifted polarizations are already distinguishable integrally without requiring a link: shortest squared lattice lengths are 6 and 7. Indeed completing the square gives length at least 89/7>7 if the second coordinate is nonzero; for second coordinate zero the minima are the diagonal entries 6 and 7.

**Two complementary shifts fix the problem.** If one comparison intertwines M,M+E₁₁,M+E₂₂ with their counterparts, U preserves both coordinate rank-one forms and is a diagonal sign matrix. Already over one full coefficient ring this yields an integral diagonal-sign comparison, because the diagonal entries are ±1 as ordinary integers. In arbitrary rank, two anchors I and D=diag(d₁,…,d_g) with distinct integer d_i likewise force U to commute with D: from UᵀU=I and UᵀDU=D follows DU=UD. Hence U is diagonal and again a sign matrix. These anchors are comparison data, not extra independent symplectic towers or external height bounds.

The exact failure at one rank-one shift is a CRT sign choice, not a missing determinant digit. The original theta examples distinguish integral cycles from local data; the additional shift pair specifies which relational information would remove that precise ambiguity.
