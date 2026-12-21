# Fifth ordinary Aut seam: exact asymmetric diagonal and three erased cross marks

Continue the [exact fifth-center theorem](automorphism-tower-perfect-rotation-fifth-center-exact-borderline.md), with p≥5, s=e−1≥2, a=T−s≥s. At the fourth rung L×K, L=J×AGL₂(Z/p^s) is complete and characteristic carry K has additive class-two chart V⊕W, V=(C_(p^s))², W=C_(p^a), bracket p^(s−1)(wv'−w'v). Write b=a−s+1. The fifth group is L×(M⋊Aut K), M=Hom(L_ab,ZK). We calculate the center-to-abelianization map, including all three fifth-rung shear coordinates.

## 1. Full abelianization of Aut K
Its additive block automorphisms are (A,B;C,d) where A invertible over Z/p^s, C divisible p^b, B arbitrary, d≡1 mod p. Consider two characters:
```
D = det of the reduced 3×3 matrix modulo p^s,
E = d mod p^b.
```
The first is multiplicative because reduction of the additive module modulo p^s is a free rank-three module; the second is multiplicative because all C B products are divisible p^b. The characters jointly surject onto U(p^s)×U(p^b)^1 (principal units on the second coordinate), taking diagonal matrices.

This is the entire abelianization. Block Gauss elimination factors every matrix into upper and lower shears and a diagonal pair. Both shear groups are derived by conjugation by diag(−I₂,1), since 2 is a unit. The SL₂(Z/p^s) part of the A block is derived by the elementary transvection commutator proof (p≥5). A pair in the character kernel is now diagonal, with det(A)d≡1 mod p^s, d≡1 mod p^b. The usual two opposite shear elimination, on the first V coordinate and W, gives the derived diagonal relation
```
(diag(1+c,1), (1+c)^(-1)),   c divisible by p^b.
```
Indeed upper shear 1 and lower shear c have Gauss pivots 1+c and (1+c)^(-1); the residual upper and lower factors have the same allowed shapes. V coefficients here are reduced modulo p^s and W coefficients modulo p^a. Taking 1+c=d^(-1) produces exactly every remaining character-kernel element. Thus
```
(Aut K)_ab ≅ U(p^s) × U(p^b)^1,
(Aut K)_ab,p ≅ C_(p^(s−1)) × C_(p^(a−s)).
```
At a=s this specializes to Euler's single determinant read. In the asymmetric regime there is a second named residue, not a longer determinant.

## 2. The full cross-shear abelian quotient
Since L is complete its inner action on L_ab is trivial. Write M=M_V⊕M_W according to ZK=pV⊕pW. Conjugation by diag(−I,1) kills all M_V in coinvariants. The scalar 1+p on W generates pM_W, so M_Ab coinvariants are at most M_W/pM_W. Conversely this quotient is invariant: the lower shear C sends the pV shore into W by multiples of p^(a−s+2). On a cyclic source of exponent p^t, t≤s, its image has order at most p^(min(t,s−1)−1), which is at most p^(min(t,a−1)−1). This is precisely a subgroup of the p-multiples in Hom(C_(p^t),pW). The W scalar d≡1 mod p also changes the W coordinate only by p-multiples. Therefore the coinvariant quotient is exactly M_W/pM_W=C_p³. The three named source exponents are (s,s,s−1), from the earlier field, affine slope, and affine determinant.

Combining the two results:
```
(Aut⁵G)_ab,p ≅ C_(p^s)² × C_(p^(s−1))
              × C_p³ × C_(p^(s−1)) × C_(p^(a−s)).
```
Here the first three factors come from the old complete companion L, the next three from M coinvariants, and the last two from Aut K. Zero-length factors are omitted.

## 3. Exact center map
At a=s the fifth center is C_p from a scalar d=1+p^(s−1)k. Under D it reads d³ modulo p^s, nonzero for p≥5 unless k=0; E is trivial. Thus as Euler found, this center splits iff s=2.

For a>s the fifth center is C_(p^(a−s))×C_p³. The diagonal center has d≡1 mod p^s, so its D reading vanishes entirely; its E reading has:
* image length max(0,a−2s+1);
* kernel length min(a−s,s−1).
In the E coordinate, of length a−s, this is multiplication by p^(s−1) in compatible principal-unit generators (zero if the factor is too short). This resolves the unequal-height phase at a=2s.

The other three central generators are in Hom(L_ab,W[p]). Since a>s, Hom(C_(p^t),pW) has length t for each named source t=s,s,s−1. Its top digit survives M_W modulo pM_W only when t=1. Hence for s=2 exactly the determinant-source central bit survives, and the two slope-source bits are derived. For s≥3 all three central bits are derived. Thus at every tall point a>s the fifth center cannot split as a central direct factor. This gives the full integral center map, not just its scalar size.

The calculation matches the earlier tetrahedral mixed-slot paradigm: the full determinant is one reading, the shorter opposite-shore unit is a second, and the three cross-shear residues preserve which source created the top digit. Identical scalar heights need not imply a split gluing. It also isolates the precise next thresholds T=2s (first nonzero fifth center), T=3s (first nonzero diagonal abelianization image on the long branch), and s=2 (the determinant shear is a live bit). These are exact ordinary-Aut boundaries and not merely numerical analogies.
