# Every hypothetical degree-57 pentagon has a connected residual graph

The [flat-chart spectrum](euler-moore-pentagon-residual-spectrum.md) has a stronger form: **no flatness assumption is needed for connectivity or for the 7 and −8 multiplicities.** In fact the residual spectrum recovers the cycle type of the marked pentagon's matching return.

Write B for the five blocks of off-cycle neighbors, R for the remaining vertices, q=k−2, H for the adjacency induced on B, D for adjacency on R, N for their incidence. The five blocks are ordered along the boundary cycle; H is a permutation lift of that cycle. Let W be the space of vectors summing to zero in each B block. Its orthogonal complement V is the five-dimensional space of block-constant vectors, invariant under H.

The exact Gram identity, valid also with nontrivial return, is
```
NN^T=(q+1)I−H−H²+(J5−I5)⊗Jq .
```
Indeed the nonzero off-diagonal entries of H and H² mark respectively the direct holes and the two-step holes. The two-step diagonal is 2; everything else across distinct columns contributes the unique common R-neighbor. There are no holes from H or H² between distinct vertices of the same column. On W this Gram operator is (q+1)I−H−H². Every eigenvalue α of H lies in [−2,2], so q+1−α−α²≥q−5. At degree 57, q=55, hence N^T is injective on W. On V the Gram has rank one: each block sum of N is the same all-ones vector on R.

The Moore B×R equation transports −I−H on W to D on N^T W. In addition D has its regular eigenvalue 52 on the constants. On ker N the R×R equation forces 7 or −8, exactly as in the flat case. The dimension is 2,699; the sum of the eigenvalues on N^T W is −270 because tr(H|W)=tr(H)−tr(A(C5))=0. So the zero trace of D gives 7 with multiplicity 1,454 and −8 with multiplicity 1,245, independent of the return. All the frequencies on N^T W lie in [−3,1]. In particular 52 has multiplicity one and R is connected for every marked pentagon.

To read the return, remove the fixed three pieces 52, 7 and −8 from the residual spectrum, map the surviving eigenvalues β to −1−β, and add back the spectrum of one C5 (the block-constant part). This reconstructs the spectrum of H. If the return has cycle lengths ℓ, H is a disjoint union of cycles of lengths 5ℓ. Its spectrum uniquely determines their multiset: the largest component length d is read from the largest eigenvalue strictly below 2, namely 2cos(2π/d); its multiplicity is twice the number of those largest cycles. Remove those cycles' spectra and iterate. Thus the unmarked residual spectrum retains the marked cycle lengths after forgetting individual sheet names.

For Hoffman–Singleton q=5 the Gram on W can vanish at α=2; this is exactly the lost constant-column sheet block of the flat chart. So the discontinuity between four residual pentagons there and connectivity here is not an artifact of imposing flatness.
