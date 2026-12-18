# Frobenius descent on every two-position linear relation via truncated jets

[Hadamard's graph-pencil calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a0c3e0ae3926f0a092fcc680abf9f145145cf241/sources/frobenius-graph-pencils-sharp-jordan-lift-depth.md) can be extended past invertible first projection. Take an arbitrary linear relation S⊂W⊕W over an algebraic closure K of F_p. Write its two marked projections as P,Q:S→W, with stacked map injective. Use one common internal W-frame, and allow changing the auxiliary S-basis. This is exactly strict equivalence of the rectangular pencil Q−zP. The analysis here concerns the finite-dimensional rank-gate sector only, not the full source axioms.

## The missing jet is a scalar positional comparison on stacked copies

Let r be the normal rank of the pencil, u=dim(S)−r, and R_j=K[t]/t^j. For finite λ define
```
ν_j(λ) = dim_K ker((Q−(λ+t)P): S⊗R_j → W⊗R_j).
```
At infinity use P−tQ. Equivalently, this is the kernel dimension of a *block-bidiagonal scalar positional map* on j copies of S: diagonal entries Q−λP and one predecessor −P. Concretely it emits Qs_i−λPs_i−Ps_(i−1) for 0≤i<j, with s_(−1)=0. It uses no inverse of either projection. These are new multi-copy tests; they are not claimed to be present in the one-shot source.

The exact formula is
```
ν_j(λ) = j u + Σ_{blocks at λ} min(j, block size).
```
Use the same expression with the regular blocks at infinity. Indeed the [Kronecker decomposition](https://perso.uclouvain.be/paul.vandooren/publications/BeelenV88.pdf) splits left, right, and regular blocks. A right singular block has a unit maximal minor at every local chart, so its kernel is one free R_j line. A left singular block has a unit maximal minor and is split injective. The regular block at the chosen λ has all but one unit invariant factor and one factor t^s, giving min(j,s) as a K-nullity. A regular block at any other point is a unit. These facts are immediate on the bidiagonal Kronecker blocks and remain true after changing bases. There are exactly u right singular blocks. Thus taking differences in j after subtracting ju yields the complete regular Jordan columns. The singular contribution is genuinely free excess, not hidden degeneration.

## Frobenius test and sharpness

Write σ for coefficient Frobenius. The single positional probe in the source is precisely the j=1 report: scalar external rank at most one gives (Q−λP), and full external rank is injective. Therefore the original gate sees only the first regular column at each λ, together with an invisible-to-comparison common baseline u. Known rank profiles are intrinsic to the field point only before the added jet tests.

The relation is conjugate by a common W-frame to its Frobenius twist iff every finite regular block partition is constant on its Frobenius orbit. The reason is that the Kronecker minimal indices are unchanged by σ, as is the infinite point. The full collection ν_j(λ)=ν_j(λ^p) is exactly this criterion. It is also equivalent to existence of a relation over F_p after a common W-frame change. To construct one, retain the singular blocks and the blocks at infinity over F_p, and for every finite orbit represented by the irreducible polynomial g use the companion blocks of g^s in F_p for the common block sizes s. The resulting stacked map remains injective. This proves existence of a frame, not equality in a prescribed frame and not a functorial frame selection.

The sharp hidden regular dimensions remain 2k+1 at jet depth k, and 4k+4 if the regular characteristic polynomial is also Frobenius invariant. The two mismatched partitions must already spend those dimensions in the regular part, by the graph argument, and adjoining any singular blocks cannot lower that cost. The companion construction is not needed for sharpness since the previous graph witnesses are relations. If comparison is to classify *two unrelated* pencils rather than a pencil and its twist, singular indices must also be read: the dimension of polynomial right-kernel vectors of degree ≤h is Σ_i max(0,h−ε_i+1), where ε_i are the right minimal indices. Its second differences count the indices, and the transpose gives the left ones. This separation explains why comparing Frobenius is easier than reconstructing the entire relation from jet nullities.

**Small check.** Add the right block [−z,1] and its transpose to Hadamard's dimension-three graph obstruction. The combined map S→W² is still injective and the pencil is singular, with u=1. At λ=α and α², j=1 gives 2 in both cases, while j=2 gives respectively 3 and 4. This realizes the missed Frobenius direction in a chart where neither projection needs to admit a global inverse.

The source comparison is explained in [the ingress notes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/notes/erp-source-ingress-and-frobenius-rank-gate.md). This is a repair in one algebraic sector, not a countermodel to the rest of the Lean declaration or a proof of global arithmetic descent.
