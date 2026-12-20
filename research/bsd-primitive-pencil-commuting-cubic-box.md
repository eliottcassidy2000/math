# Three commuting bad pencils would force a forbidden affine cube on a Weierstrass cubic

[Hadamard's linear bank](https://github.com/eliottcassidy2000/math/blob/cb0729472bf617975a04e99a881db728daa27935/research/hadamard-bsd-primitive-pencil-linear-bank.md) charges each bad pencil to the conjugates it identifies. On a short Weierstrass cubic over a characteristic-zero base k, there is a stronger geometry-specific statement: if the coordinate field F=k(x,y) is Galois abelian over k, **any three different rational directions contain a primitive one**, regardless of the degree. The bound is sharp. Here a direction is a rational affine linear pencil z=ax+by, and primitive means k(z)=F.

The statement also holds whenever every bad pencil has a nontrivial automorphism of F fixing its value, and the available automorphisms can be chosen pairwise commuting. In particular, if 3 does not divide [F:k] and Aut_k(F) is abelian, normality of F over k is not needed. The argument works for a Weierstrass cubic after the usual rational changes to short form and in characteristic other than 2 and 3, for separable F.

## The affine cube

Suppose three different bad directions each have a nonidentity automorphism g_i fixing z_i, and that the three commute. Put P=(x,y) and v_i=(g_i−1)P. Each v_i is nonzero since P generates F, and lies on the distinct k-defined line ker(z_i) through the origin. The mixed difference (g_i−1)(g_j−1)P lies on both direction lines: applying an automorphism over k preserves the line, and commutation gives the two expressions. Thus it vanishes. The eight conjugates obtained by taking each g_i zero or one time are consequently the corners of the affine cube
```
P_c + ε₁ v₁/2 + ε₂ v₂/2 + ε₃ v₃/2,    ε_i=±1,
P_c=P+(v₁+v₂+v₃)/2.
```
The argument does not need to assume eight distinct corners.

Write v_i/2=(a_i,b_i) and P_c=(a_0,b_0). Insert the corners in y²−x³−Ax−B=0. The coefficient of ε₁ε₂ε₃ after reducing ε_i²=1 is −6 a₁a₂a₃, so one direction, say i=3, is vertical and b₃≠0. The coefficients of ε₁ε₃ and ε₂ε₃ are then 2b₁b₃ and 2b₂b₃. Hence b₁=b₂=0, forcing two horizontal directions, a contradiction. These are exact signed differences (Walsh coefficients); no bound on heights was used.

In the abelian Galois case, every proper intermediate pencil field has a nontrivial fixing subgroup and the choices commute. If 3 does not divide [F:k], each bad pencil on the cubic has fibre degree two, hence necessarily supplies its own involution even in a nonnormal extension.

Sharpness over Q: take E:y²=x³−2x+3 and P=(sqrt(2),sqrt(3)); the discriminant is nonzero since 4(−2)³+27·3²=211. The two coordinate pencils have degree-two images inside the biquadratic field, so neither is primitive. This is an affine square of conjugates, and the cubic excludes extending its directions to an affine cube of the specified kind.

## An additional bound without assuming commutation

Let A=|Aut_k(F)|. The relative-degree-two bad directions inject into involutions: an involution giving the same value in two distinct directions fixes P. Their set S is product-free. Indeed if g,h,gh all lie in S, then g and h commute (since all three are involutions), and the three distinct directions would contradict the cube argument. Thus S and gS are disjoint for g∈S, giving |S|≤floor(A/2). Retaining Hadamard's one-conjugate budget B₂+2 B₃≤D−1, where D=[F:k], yields
```
number of bad directions ≤ floor((D−1 + floor(A/2))/2).
```
If 3 does not divide D the stronger bound is simply floor(A/2); if D is odd the earlier floor((D−1)/2) remains. These bounds select a primitive pencil; none alone supplies the sector inequality for that pencil in the manuscript.

## Archive bridges

* [Unmarked versus named common sector](https://github.com/eliottcassidy2000/math/blob/7efcf390dce1c05fd2a20c87e8178b2878dba898/research/gauss-bsd-rationality-named-sector-double-coset.md): retain the actual coordinate-fixing automorphisms; multiplying marginal proportions would not recover a commuting triple.
* [Signed octahedral box comparison](https://github.com/eliottcassidy2000/math/blob/e244be39194777aa5b37998eeb1b81ba4d47b55d/research/euler-octahedral-integral-gluing-higher-shores.md): a third signed difference isolates a genuinely three-direction term. Here the surviving cubic coefficient forces one vertical direction, and two quadratic differences finish the obstruction.
* [S6 outer register](https://github.com/eliottcassidy2000/math/commit/0d919480abfd936f883f5788c0590ccafc65985d): the argument uses the action on the named point and rational pencil, not the abstract isomorphism type of an automorphism group.
