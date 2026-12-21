# A sharp canonical inverse seam for several equally tall rails

This extends [the one-rail center–abelianization test](./automorphism-tower-center-abelianization-diagram-sharp-canonical-receipt.md). It is an exact statement about what this diagram alone retains, not a classification of the full next center of a group tower.

Let p be odd, R=Z/p^T, Z=R^r ⊕ Z0, A=R^r ⊕ A0. The two short groups have exponents p^ζ and p^α (zero exponent length means the group is trivial), with α,ζ<T. In the long bases let i:Z→A be diagonal with entries p^e_j, 0≤e_j≤T, and let the other blocks of i vanish. Put E=max e_j and c=max(E,α,ζ).

**Theorem.** Every homomorphism h:A→Z equivariant for every automorphism of i is zero on all blocks except its diagonal long block, and on that block
```
h_jj = p^(E-e_j) λ,  λ ∈ p^c R.
```
The coordinate with e_j=E reads λ uniquely. Consequently the receipt bank is cyclic of order p^(T−c), irrespective of the number of equally tall registers. If a long rail of i is completely blind (E=T), there is no nonzero universal receipt.

**Necessity.** Independent simultaneous negations of the jth long source and target, and independent negations of A0 and Z0, force the asserted diagonal support: 2 is invertible. Independently changing a long target scale by 1+p^(T−e_j) when e_j<T forces p^e_j | h_jj; when e_j=T one instead negates that target independently and h_jj=0. Choose a rail k with e_k=E. The compatible elementary shear adding the kth coordinate to the jth in A and adding p^(E−e_j) times the kth coordinate to the jth in Z gives h_jj=p^(E−e_j)h_kk. A shear A0→R e_k in A with no change in Z forces h_kk to kill the entire image subgroup p^(T−α)R, so p^α | h_kk. A shear R e_k→Z0 in Z with no change in A forces p^ζ | h_kk.

**Sufficiency.** Given a diagram automorphism (U on Z,V on A), its long entries satisfy V_jk p^e_k = p^e_j U_jk (mod p^T). For the proposed h the long entry of hV−Uh is (λ/p^E) p^(2E−e_j−e_k) times that congruence, computed with integer representatives. This vanishes since 2E≥e_j+e_k. Cross terms vanish because λ is divisible by p^α and p^ζ. This proves equivariance for every diagram automorphism, not only the elementary generators.

**Tower consequence.** If this is the intrinsic center-to-p-abelianization diagram of a finite group H with p-primary center, and c+E≥1, then g↦g h([g]) gives a central automorphism of H for each such h: hi=p^Eλ on each long center and zero on the short center. Under composition the bank uses λ⋆μ=λ+μ+p^Eλμ. It is cyclic of the same order p^(T−c) by odd-prime LTE (if E=0 and c≥1, use ordinary principal units). This counts only the receipts forced by the diagram; the actual group may distinguish more named rails than the diagram can.

**Design test.** Duplicating a long counter does not supply independently reusable next-rung digits in this split information class. Disconnecting one rail completely makes the universal read disappear, even if another rail is perfect. To preserve one counter while restarting another, the group must distinguish them before diagram reduction, e.g. by characteristic companions or a functorial commutator mark. This is the same distinction as retaining the named Hamiltonian path in a tournament chart rather than trying to reconstruct a named lift from an unmarked orbit.
