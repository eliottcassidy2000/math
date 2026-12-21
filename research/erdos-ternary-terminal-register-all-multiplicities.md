# Every multiplicity of the ternary terminal register completes in one step

The final transition in the [nine-point tournament tower](erdos-ternary-wreath-ninth-first-complete-rung.md) is not special to the three-copy bank. For every integer m≥1, put B=GL3(F2), let V be its natural module, and let
```
F_m=(V⊗F2^m)⋊B.
```
It is centerless and not complete, but its ordinary automorphism group is complete. Explicitly, with E=Z¹(B,V) (the nonsplit four-dimensional module in the linked proof),
```
Aut(F_m)=(E⊗F2^m)⋊(B×GL_m(F2)).
```
Its order is 2^(4m)·168·|GL_m(F2)|. Thus merely adding more parallel registers of this same kind cannot lengthen this terminal transition.

For F_m, the base is its characteristic largest normal 2-subgroup. The B quotient cannot dualize: matching the natural summands requires a nonzero intertwiner from V to the quotient-twisted V. Irreducibility makes that map invertible, realizing the quotient map by an element of B itself, since B is the full linear group on V. The natural scalar commutant leaves exactly GL_m on the multiplicity space. The cocycle space is E⊗F2^m, with principal space of dimension 3m and full dimension 4m by the six-bit calculation in the linked note. Hence F_m has outer automorphisms for every m, even m=1.

For m≥2, in the new group the abelian module E⊗F2^m is its characteristic largest normal 2-subgroup. In its quotient B×GL_m the factors are characteristic by their distinct simple types when m≥4, or by perfect derived factors and centralizer when m=2 (GL₂(F2)≅S3, with second derived subgroup trivial). When m=3 the only possible exchange is blocked since [B,E⊗F2^m] is proper, whereas [GL_m,E⊗F2^m] is the whole module. The quotient of the module by its B-commutators is natural F2^m, forcing the GL_m automorphism to be inner. After removing it, the B-commutator submodule is V⊗F2^m, on which a matching operator commuting with GL_m acts only on V; hence the B automorphism is also inner. The commuting units left are trivial since End_B(E)=F2 and the natural GL_m commutant is scalar. Finally any cocycle restricts on B to an invariant class in H¹(B,E)⊗F2^m under GL_m. There are no such nonzero invariant classes. Once this restriction is made zero by subtracting a principal cocycle, the values on GL_m lie in E^B⊗F2^m=0. Thus the group is centerless with no outer automorphisms.

The one-copy case does not have a second linear group to kill invariant cocycles. Instead use the short exact sequence 0→V→E→F2→0. Its nonsplitting and E^B=0 imply the connecting map H⁰(B,F2)→H¹(B,V) is injective, and it is an isomorphism because both sides have dimension one. The next term H¹(B,F2) is zero since B is perfect, so H¹(B,E)=0 by the long exact sequence. The quotient has no surviving outer automorphisms, as its V submodule is characteristic for this purpose: [B,E]=V recovers it, and V is the natural module. The commuting units are again trivial. This proves completeness at m=1 as well.
