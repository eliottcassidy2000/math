# The shortest tall carry passes a full affine factor to its next ordinary Aut

In the [exact sixth-rung model](automorphism-tower-shortest-tall-carry-outer-agl3.md), write the residual sixth factor as Q=(X⊕Y)⋊(k××D), D=Aut(B), X=Y=k³. The external scalar scales both banks; D fixes X and acts through dual GL₃(k) on Y. By [the perfect-residual centralizer test](euler-tall-sixth-perfect-residual-centralizer.md), X is characteristic in Q. Put R=Q/X=Y⋊(k××D) and let χ:R→k× be the external scalar. Then the **ordinary** automorphism group of this residual factor is
```
Aut(Q) ≅ AGL₃(k) × Aut(R)_χ,
Aut(R)_χ = {σ∈Aut(R): χ∘σ=χ}.
```
This is an exact factor computation, not yet a claim that the other sixth-rung direct factors all remain characteristic in their product with Q.

**Proof.** Regroup Q=X⋊R. Any automorphism induces A∈GL(X) and σ∈Aut(R); the action compatibility is Aχ(r)=χ(σr)A. For invertible A this is precisely χ∘σ=χ. Every such pair lifts by the given split presentation, with A and σ independent. The remaining choices are crossed cocycles R→X.

All such cocycles are principal. Choose an external unit u with χ(u)≠1, and subtract a principal cocycle so that the cocycle vanishes at u. Every element of k××D commutes with u, so the crossed cocycle identity on the two products forces its value on that whole subgroup to be zero (χ(u)−1 is invertible). Its restriction to Y is a homomorphism of additive groups, and must intertwine the dual D-action on Y with the trivial D-action on X. In particular a scalar in the outer GL₃ factor of D scales Y by a nonidentity factor, so every such homomorphism vanishes. Thus the normalized cocycle is zero. The group of principal cocycles identifies faithfully with X because χ is nontrivial. The actions of A and σ on principal cocycles are respectively A and the identity, proving the product formula.

The actual new affine factor is therefore not just an outer obstruction: the fourth-port calculation separates the three unchanged input slopes from the asymmetric dual bank, and one ordinary step on Q makes the unchanged slopes into the complete affine factor. The outstanding task is the χ-preserving automorphism group of R and characteristic separation in the full sixth product. No exact complete rung of the tall family is asserted.
