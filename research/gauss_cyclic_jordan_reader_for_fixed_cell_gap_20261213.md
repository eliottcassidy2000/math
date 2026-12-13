# Read integral rotation debt from the modular Jordan blocks

This sharpens the [relative homology gap law](https://github.com/eliottcassidy2000/math/blob/9254df12d0a550b055e322fbde7995e7e380dbf6/research/gauss_fixed_edge_quotient_homology_gap_law_20261213.md) and supplies a short independent reader for the [augmented Chan–Pak flag computations](https://github.com/eliottcassidy2000/math/commit/39055909295b3196624e654a6716be52e6d6739d). It does not assume that an integral module splits into a fixed and a regular summand merely because its mod-p Jordan form does.

Let G=C_p with p prime, M a finite-rank Z-free G-module, a=rank(M^G), b=the number of Jordan blocks of g on M/pM, and c=the number of blocks of full length p. The exact formulas are
```
H_1(G;M) = (Z/p)^(a-c),       H_2(G;M) = (Z/p)^(b-a).
```
The periodic cyclic resolution gives H₁=M^G/NM and H₂=ker N/(g−1)M, where N=1+g+⋯+g^(p−1). The invariants M^G are saturated in M, so reduction on them injects into M/pM. Since H₁ is killed by p, its dimension is a minus the rank of N mod p. Over F_p, N=(g−1)^(p−1) and that rank is c. On the coinvariants the norm has torsion-free image and is a rational isomorphism onto its image, so H₂ is precisely the torsion subgroup of M_G. It is killed by p, since [Nx]=p[x]. Its dimension is dim(M_G/pM_G)−rank(M_G)=b−a. Higher positive homology alternates these groups.

At p-cofactor 9,777,541 the bottom H₂ has (a,b,c)=(2,2,1). This predicts exactly one factor seven in the map onto H₃ once the endpoint groups are known torsion-free, and no such cokernel on H₂. The top H₄ needs a separate read because three homology rows now intervene. At 11,532,043 the bottom H₃ gives (4,4,4): no positive group homology is left, a conclusion available without splitting its integral lattice into regular copies. At 9,960,169 the bottom H₃ gives (1,1,0), forcing index seven at H₄.

For the cyclic rank-one case every odd gap can be realized: take the free scalar C_m action on the odd sphere S^d in complex coordinates, add a disjoint fixed basepoint and suspend n times. The source is Sⁿ∨Sⁿ⁺ᵈ and the target is the analogous suspension of the lens space with a disjoint basepoint. The two distinguished degrees are 1 and m; the intervening odd group-homology degrees carry Z/m, as the gap law predicts. For d=1 this is the explicit circle model of the sixteen-vertex quotient arrow. Compare [Hardy’s odd-gap necessity for an action with exactly two rank-one homology groups](https://github.com/eliottcassidy2000/math/commit/5c3b9b6eaecf5c74a889f10cadf7f0b3fba2583a).
