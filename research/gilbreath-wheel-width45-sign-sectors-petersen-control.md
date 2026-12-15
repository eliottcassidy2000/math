# Independent sign sectors disprove the natural Petersen identification at width 45

The [wheel cut width](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md) has a rank-45 flattening between the prime blocks (3,5,13,17) and (7,11). The [duad switch graph](https://github.com/eliottcassidy2000/math/blob/514285354e3a1799a0263b5833a766f01ebb2930/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) also has 45 edges. Here is an exact distinction that matters for the signed CRT wall: a compatible split into common plus/minus sectors is present on each side, but their ranks are not Petersen's.

Center the cut indicator T on all six prime factors. Let R_L negate each residue in the left block and R_R negate each independently in the right block. The four independent sign projections (1+sR_L)(1+tR_R)T have flattening ranks
```
            right +    right −
left +        23         22
left −        23         22
```
Consequently the cut compressed after *global* reflection projection has rank 45 for either parity: the even sector is the block diagonal sum of ++ and −−, while the odd sector is the off-diagonal sum of +− and −+. Allowing arbitrary global parity does not require 90 coordinates to evaluate one fixed combined cut. Rather, **neither parity truncation reduces the optimal cut's 45-dimensional intermediate rank**. The row spaces at right are the same 23- and 22-dimensional spaces for either choice of left sign.

**Upper bound and certificate.** In the centered right factors, the mod-7 dimensions are 3 even and 2 odd (three antipodal pairs before removing the constant), and the mod-11 dimensions 5 even and 4 odd. The product has 23 even and 22 odd dimensions. For lower bounds, the following exact modular rank replay uses p=65521. Construct the integer tensor by taking the indicator of [u−5141]_W≥127627 and applying each integer centering I_i:v→(p_i−1)v−sum_i(v). Arrange rows in lexicographic units for 7,11 and columns in lexicographic units for 3,5,13,17, yielding the 60-by-1536 matrix M. Enter this loop into any ordinary modular row reduction. Reversal of either index is precisely simultaneous unit negation on that block.
```
for s in [+1,−1]:
  for t in [+1,−1]:
    A[i,j] = M[i,j] + s M[i,1535−j]
             + t M[59−i,j] + s*t M[59−i,1535−j]
    print(rank_mod(A,65521)) # 23,22,23,22
```
All computations use integers: replace the left and right signs only after applying the six centerings. Nonvanishing mod p proves the corresponding lower bound over Q.

**Petersen and torsion control.** The 45 edges of KG(6,2) are unordered pairs of disjoint duads. On this canonical coordinate representation an involution on the six underlying labels can have one, two, or three disjoint transpositions. It fixes 9, 5, or 9 edges respectively, by taking disjoint unordered pairs of the 15 duads and checking whether they are setwise fixed. Thus its even/odd ranks are 27/18 or 25/20 (the identity gives 45/0), not the wheel's right 23/22. For the [level-5 torsion/Petersen archive](https://github.com/eliottcassidy2000/math/blob/649f633f9283fd49540fd0e4f53c3d393ae5497d/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md), a split projective involution acts on the six points with two fixed points, hence has two transpositions and gives 25/20. There is no equivariant identification carrying the wheel split to these natural edge representations. This does not rule out a different representation or change of arithmetic input, and does not label Ogg primes by the compression coordinates.

The marked 21 wedge raises the separate issue of choosing a common sign in local charts. The rank table illustrates why keeping only one global sign sector is not the same as choosing or checking each local sign, but is not a solution to that wedge constraint or the Gilbreath prime problem.
