# Optimal paired seams force a genuine central factor; its next center is computable by a scalar test

Let a finite group G have p-primary center Z and paired diagram i:Z→(G_ab)_p as in the seam project. Assume its additive reverse-read bank has total Smith length S, largest length M>0, and achieves maximum height T=2S−M. Then **every height-T rail has defect zero**: set E=T−S=S−M, and insert the common address w_i=p^(2E) at all rails. At any height-T rail of defect e its order is p^(T+e−2E)=p^(M+e), so e=0. Thus these rails are split factors at the level of the actual group, not merely the diagnostic diagram. Projection to the height-T coordinates of (G_ab)_p defines a retraction onto the central subgroup C=(C_(p^T))^d, and G=C×H with H having center and p-abelianization exponents strictly less than p^T. This is true at optimum regardless of where the split cut falls.

## Exact center of the next ordinary automorphism group

More generally let G=C×H with C=(C_(p^T))^d, d≥1, and write p^u and p^v for the exponents of Z(H)_p and (H_ab)_p. Assume max(u,v)<T. Then an automorphism lies in Z(Aut G) exactly when it is diagonal, with a common scalar a∈(Z/p^T)^× on C and β∈Z(Aut H) on H, satisfying
```
β|Z(H)_p = a·id,       β_ab|(H_ab)_p = a·id.
```
Here p is odd. In particular the kernel of restriction to H is exactly C_(p^(T−max(u,v))) if max(u,v)>0, and the full unit group if max(u,v)=0. The p-primary part of that kernel has exponent p^(T−max(1,u,v)).

**Proof.** Write any automorphism as a block matrix of homomorphisms (X,f;g,Y), where f:H→C and g:C→Z(H)_p. The image of f is in pC, by v<T. Surjectivity on projection modulo pC therefore makes X invertible. Factoring out the two triangular shears reduces the matrix to diag(X,Y−gX⁻¹f), so the second block there is an automorphism. The subtracted map has image in pZ(H)_p. For any homomorphism k:H→pZ(H)_p, the correction id+k is invertible: it is identity modulo the center, and on the p-center it is identity modulo p, and is identity on the prime-to-p center. It follows by composing the reduced diagonal automorphism with such a correction that Y itself is an automorphism. Thus diagonal automorphisms and the two Hom shear families generate the full Aut(G), without a characteristic-factor hypothesis.

Commuting with (−I_C,id) forces both off-diagonal maps to vanish, since they have odd-power orders. Commuting with the diagonal automorphisms forces β central and X scalar (commuting with elementary transvections suffices for d>1). The shears require βg=ga and af=fβ for every g,f. The g maps read every p-central element and the f maps separate the whole p-abelianization, giving precisely the two scalar conditions. The converse follows from the same generators. The kernel order follows by taking β=id.

## Relevance to a tower compiler

A height-optimal paired diagram cannot be implemented by a directly indecomposable group unless the whole group is the one cyclic factor. More positively, the optimum supplies an exact one-rung test: a proposed surviving mode of the companion must induce the *same* scalar on the p-center and p-abelianization in order to pair with the high cyclic rail. This turns the readout-only optimization into a constraint on an actual ordinary Aut step. It does not classify the later tower, since the new group includes off-diagonal shears, and does not implement a Minsky instruction.
