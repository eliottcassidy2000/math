# The delayed affine compiler cannot uniformly output finite presentations

This sharpens the presentation boundary in [Littlewood's ordinary-Aut construction](https://github.com/eliottcassidy2000/math/blob/788795daef555132a75aa0919f2dac74c80c2773/research/littlewood-halting-two-supplied-generators-infinite-centerless.md). Its outputs are individually finitely presented, but no total algorithm can output a finite presentation of the correct group, even on arbitrary unnamed generators. This does not rule out other finitely-presented families.

Use A_q=(Z[1/q],+). The nonhalting group G_∞=(A₂⊕A₃)⋊Z has the finite ascending-HNN presentation ⟨x,y,t | [x,y]=1, txt⁻¹=x², tyt⁻¹=y³⟩. Indeed its translation group is the ascending union of the conjugated copies of Z² under t⁻¹. The halting groups G_p add only yᵖ=1; the second coordinate becomes F_p since 3 is invertible modulo p. In Littlewood’s names take x=a³(tat⁻¹)⁻¹ and y=(tat⁻¹)a⁻², where a=(1,1); conversely a=xy.

A surjection sends the derived subgroup onto the derived subgroup. For these seeds the derived subgroup is (T−1) times the translations. Thus G_∞′=A₂⊕2A₃ has rational rank 2, while G_p′=A₂⊕F_p has rational rank 1. No halting G_p can surject onto G_∞.

Now suppose P_M were a uniformly computable finite presentation of the correct abstract seed. Existence of a surjection P_M→G_∞ is semidecidable: enumerate images of the finite generator list as words in x,y,t, check all relators using the decidable word problem in G_∞, and simultaneously try words in those images for each of x,y,t. A successful triple certifies generation, not merely a homomorphism. This accepts exactly the nonhalting machines, since their seed is G_∞. Contradiction.

General fence: for a fixed finitely generated target Q with decidable word problem, no total finite-presentation compiler realizes the complement of halting by “the seed surjects onto Q.” Even one target distinguishes the two branches. In the affine example, rational rank of the commutator supplies the obstruction to a false surjection. The previous bounded-word construction is not contradicted: infinitely many relators cannot be checked together by the enumerator.
