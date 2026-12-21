# Shortest tall branch: the sixth perfect residual isolates the unacted-on shear bank

Use [the exact sixth group](automorphism-tower-shortest-tall-carry-outer-agl3.md) at p≥5,e=3,T=4. After removing the two old complete companions, write that group as
```
Q = (X⊕Y) ⋊ (k× × D),   D=Aut B,
X=k³, Y=k³, k=F_p.
```
The external k× scales both X,Y. D acts trivially on X and through the dual of its quotient GL₃(k) on Y. Then the centralizer of the perfect residual of Q is **exactly X**. Thus X is characteristic in the pure residual Q, not merely an arbitrarily chosen direct-sum plane.

**Proof.** Use B's characteristic abelian normal module N=S⊕(W⊗k³), where S=sl₃(k), and quotient F=AGL₂(k). In D, the upper outer linear group GL₃(k) acts on the multiplicity of W and its dual on the outer transfer rows. Its SL₃ subgroup is perfect and hence lies in Q^(∞). Its commutators with the W module, the transfer rows, and Y span each entire module: the natural and dual representations each have no trivial quotient. These modules also lie in the perfect residual, since for each finite derived step the same commutator argument puts them into the next step.

The perfect residual also maps onto the lower SL₂ and its translations in F. One way to see this is surjectivity of the derived-series images under D→F: F^(∞)=k²⋊SL₂(k), because SL₂ is perfect and its commutators span translations. It follows too that the perfect residual contains [k²⋊SL₂(k),S] (action via the projection), though that inclusion is not needed below.

Write a prospective centralizer element as (x,y;u,d), with u∈k× and d∈D, and project d to the upper GL₃ and the lower F. Commuting with lower perfect quotient forces its F-coordinate trivial (the lower affine faithful action gives trivial centralizer). Commuting with upper SL₃ forces its GL₃-coordinate to be scalar v: elementary transvections have only scalar common centralizers. Now commute with the entire W⊗k³ module, on which an element in this kernel acts by v on multiplicity and can add a transfer to S. This forces v=1 and the transfer to vanish, since the transfer map W→S is nonzero. Thus d lies in N. Commuting with Y forces u=1. Commuting with upper SL₃ kills the W component of d and kills y. Only d∈S remains.

The lower perfect quotient then requires this last S element to be fixed by both translations and SL₂(k). Under SL₂, the only fixed traceless block is a multiple of H=diag(1,1,−2); translations send H to H−3U_t. As p≥5 this forces zero. Conversely X commutes with the perfect residual because its action factors through the external k× and X is abelian. This proves the claim.

The two old companions have perfect residuals of trivial centralizer. Therefore the same centralizer across the whole sixth group identifies the original three-dimensional X intrinsically, without assuming that the other components of the sixth group have already been classified as characteristic factors. This rules out any seventh-rung exchange of X with the dual three-dimensional bank Y, and sharpens the distinction from the narrow square-matrix tower where the two legs eventually exchange by transpose. It does not yet compute all remaining normalizers or decide the complete rung.
