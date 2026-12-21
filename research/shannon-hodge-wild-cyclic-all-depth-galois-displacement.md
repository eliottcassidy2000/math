# Wild cyclic Galois displacement at every scaled guard and depth

Extend [Euler's one-step transvection](https://github.com/eliottcassidy2000/math/blob/24f8c8f296a34b54cff582bd54c7289f68a40bda/research/euler-hodge-wild-cyclic-unit-galois-transvection.md) using [the scaled trace-guard filtration](./shannon-hodge-wild-cubic-all-depth-scaled-trace-guards.md). Let O be a cyclic, totally ramified cubic over Q3, with different exponent 4, tau=Tr/3, K=ker tau. Put J=3^e K+3^s Z3 for 1<=e<=s<=2e. Write G_i for the image of U_i=1+pi^i O in U1/(1+J); let D=sigma-1 for a generator of the Galois group, using additive log coordinates.

Then the complete Galois module at depth one is
```
G_1 = Z/3^(s-1)  (trivial)
      direct sum Z_3[zeta_3]/3^e  (sigma acts as zeta_3).
```
In particular its fixed group is C_(3^(s-1)) x C3, its first displacement image is C_(3^e) x C_(3^(e-1)), and the norm is 3 on the scalar factor and zero on the cyclotomic factor. The nilpotence index of D on the nontrivial part is exactly 2e. This is an integral module, not just an abstract abelian group.

The entire marked-depth displacement ladder is:
```
i=1: b_i=0
i=3k,   k>=1: b_i=2k
i=3k+1, k>=1: b_i=2k
i=3k+2, k>=0: b_i=2k+1.
```
For every r>=1,
```
D^r G_i = (zeta_3-1)^(b_i+r) K modulo 3^e K.
```
Thus putting L=max(0,2e-b_i-r), its exact Smith exponents are floor(L/2),ceil(L/2) and its order 3^L. Every kernel size follows by dividing the known |G_i| by 3^L. This generalizes the transvection at e=1 to a length-2e nilpotent transport clock; increasing the scalar thickness s leaves every displacement image unchanged.

For example, at e=3,s=6 the depth-one module has scalar C243 and two cyclic C27 factors, but D's six successive image sizes are 243,81,27,9,3,1. At depths 3,4 the two image filtrations agree; depth 5 advances the displacement by one more valuation. The square-and-cube repair and norm are different operations.

## Proof

The earlier log calculation at d=4 cyclic identifies log U1 with M=3Z3 direct sum K and log(1+J)=J. Hence the scalar summand gives the stated quotient. On K over Q3, sigma has minimal polynomial X²+X+1, since the fixed space in the whole cubic field is Q3 and tau restricts to identity there. The integral K is therefore a torsion-free rank-one module over the DVR Z3[zeta_3]. Every such lattice is free of rank one. Set delta=zeta_3-1, a uniformizer with delta²=-3 zeta_3. On K, D multiplies by delta. This proves the full module formula.

For i>=2, log U_i=I_i=pi^i O. Decompose O=Z3 direct sum K via tau and let p_K be the projection. Our earlier trace formula gives
```
tau(I_i)=3^t Z3, t=floor((i+4)/3)-1.
```
The index of I_i in O is 3^i; therefore the index of K intersect I_i in K equals 3^(i-t). Also I_i intersect Z3=3^ceil(i/3) Z3. Projection onto K gives an exact isomorphism
```
p_K(I_i)/(K intersect I_i) = tau(I_i)/(I_i intersect Z3).
```
To see it, a projected vector has a lift in I_i; send it to the scalar coordinate modulo the scalar intersection. The map is onto with kernel K intersect I_i. It follows that the index of p_K(I_i) in K is 3^(i-ceil(i/3)). The projection commutes with sigma, so p_K(I_i) is a delta-power sublattice of the rank-one DVR module K. Its exponent is i-ceil(i/3), which is exactly the displayed b_i. At depth 1 the projection of M is all K. Apply D^r, which kills scalars for r>=1 and multiplies K by delta^r; reduce by J intersect K=3^e K. Since the index of delta^j K is 3^j and 3^e K=delta^(2e)K, the image length is L. In a ramified quadratic DVR modulo delta^L, the underlying Z3 Smith factors are 3^floor(L/2),3^ceil(L/2); this follows directly from delta² being 3 times a unit, or from the successive dimensions of the 3-power quotients.

The formulas apply to the scaled trace-guard coefficient orders, not to a geometric cycle lattice.

## Transfer dictionary

The cyclotomic displacement direction is the named extra datum in the observation/gluing atlas's clock-versus-cokernel and ramified Frobenius cards. The prior cyclic automorphism-tower norm law separates a norm kernel from a marked displacement: here the exact rank-one DVR module supplies all powers of the displacement. The golden-quintic phase comparison retains the extension rather than splitting scalar lines; here scalar transport really splits at depth one by tau, while at depth j=1 an ideal's scalar coordinate need not lie in the ideal. The projection exact sequence is the precise repair for that seam.
