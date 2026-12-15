# Full icosahedron: 14 ternary and 15 quinary rows for exact local orthogonality

Continue the [Petersen Golay/orthogonality split](https://github.com/eliottcassidy2000/math/blob/31626563a33f491ffa4c383217fd98d5efa28eab/research/petersen-two-golay-marks-nine-integral-orthogonality.md) on the full orientation double cover, using [the twenty-face icosahedral matrix](https://github.com/eliottcassidy2000/math/blob/b74b9b3a64d6ad16537ee5b53c26631e9617088f/research/icosahedron-five-marked-face-integral-repair.md). Saturate the input via coordinates (x_i−x_11 for i<11, 3x_11). The new 20×12 matrix L retains the first eleven original columns and replaces column 11 by ones. Keep all twenty rows fixed. The minimum number of additional rows B to make (L;B) self-orthogonal is:
- 9 modulo 3, 14 modulo 9 and over Z_3;
- 9 modulo 5, 15 modulo 25 and over Z_5.

## Proof and replay
Put S=−L^tL. At both primes its unimodular part U has dimension eight and nonsquare determinant. Its orthogonal complement is pT, with T unimodular of rank four and nonsquare determinant, hence Witt index one. Here are the actual Schur complements, with entries reduced and then divided by p:
```
p     det U mod p       T mod p
3     2                 [2 1 1 1; 1 2 1 1; 1 1 2 1; 1 1 1 2]
5     3                 [4 0 0 3; 0 2 0 1; 0 0 4 3; 3 1 3 1]
```
Both displayed T matrices have determinant 2 in the corresponding field. Replay by taking the first available unit diagonal pivot in the current order (move it to the front of the remaining block), or, if none exists, the first nonzero off-diagonal entry x_ij mod p in lexicographic order, replacing e_i by e_i+e_j before pivoting. For each pivot take the Schur complement modulo p². The product of the eight unit pivots gives det U mod p; the last four-by-four block gives the table.

Modulo p, eight rows would force the nondegenerate rank-eight quotient to be isometric to the standard dot product, impossible by the determinant. Nine suffice by adding a suitable line to U. Modulo p², the kernel of B mod p must be totally isotropic for T: vectors from the kernel have outputs divisible by p, so their pairings vanish mod p². Hence the image has dimension r≥11 and radical dimension r−8. In a nondegenerate ambient space t≥2r−8≥14. If t=14, removing three hyperbolic planes through that radical leaves U. The required ambient determinant is therefore (−1)^3 det U. This is square at p=3 and nonsquare at p=5. This rules out 14 at 5.

For the upper bound, lift an isotropic line of T over Z_p and split off a hyperbolic plane. Write T=H⊕⟨a,b⟩. In three hyperbolic planes realize pH by (v,pw), and the other two lines by v+(pa/2)w and v+(pb/2)w, using v·w=1 in each plane. The resulting ambient form U⊕H³ is standard at 3 and becomes standard after adding one appropriately chosen unit line at 5. This works at every depth. The change of one mark is exactly the square class of −1, not a difference in rank or number of missing directions. Here “standard” means isometric to the dot product over Z_p, not over the reals.
