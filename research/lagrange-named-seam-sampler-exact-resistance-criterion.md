# The named XOR seam sampler has an exact resistance criterion

[Neményi's named sampler](https://github.com/eliottcassidy2000/math/blob/c38392ab94c608e76802accc9e7ff865eeaf2347/research/nemenyi-retirement-tree-named-seam-and-electrical-contraction.md) uses two identical singleton-boundary cliques. The same law is possible with *anisotropic, unequal shores*, and the following criterion says exactly when. This is a finite electrical result, not a statement about unrestricted Erdős #600.

Take two arbitrary connected conductance graphs, each with n≥2 equally named boundary vertices, and join matching names across the shores with seam edge weights w_i>0. Let L₁,L₂ be the boundary Laplacians after eliminating the interiors, and G=L₁⁺+L₂⁺ the sum of their pseudoinverses. For equal unit seam weights, the law “force one uniformly random seam label, then include all other labels independently with the same probability” holds **if and only if**
```
G = η(I−11ᵀ/n)
```
for some η>0. Equivalently, the sum of the two boundary effective resistances is the same, 2η, for every pair of distinct names. It is not necessary that either shore separately have a constant pair resistance.

## Named coefficient law for arbitrary shores

Work after electrical contraction, which preserves the named generating polynomial up to a constant independent of all seam weights. For any nonempty set S of matching labels, the coefficient of ∏_(i∈S) w_i in the tree generating polynomial is
```
 τ₁ τ₂ det[(e_i−e_r)ᵀ G (e_j−e_r)]_(i,j∈S∖{r}),
```
where r is any label in S, τ_i is the boundary-shore tree polynomial at its fixed weights, and the empty determinant is one. Force edge r and contract it. The shores now share only vertex r before other seam edges are added, so their tree polynomial is τ₁τ₂. Ground at r. A remaining seam edge contributes one column with opposite terminal incidences on the two shores. The matrix determinant lemma for those rank-one updates gives exactly the displayed minor, since the grounded inverse represents the pseudoinverse form on every e_i−e_r. This also proves independence of the chosen reference label.

For |S|=2 the coefficient divided by τ₁τ₂ is the sum of the two effective resistances. The uniform-force, common-Bernoulli sampler assigns equal singleton weights and a ratio 2η between each pair and each singleton, with η=λ/(1−λ). This forces equality of every pair distance; double centering the distance matrix recovers G=η(I−11ᵀ/n). Conversely at this G, a set of size k has matrix η(I+11ᵀ) on the k−1 remaining nodes, with determinant k η^(k−1), exactly the normalized weights of the sampler with λ=η/(1+η). This recovers λ=2/(κ+2) for the two identical κ-clique shores.

## Exact sampler with nonuniform seam weights

When the criterion holds, put q_i=ηw_i/(1+ηw_i). Choose the forced label J with probabilities proportional to q_i, **not** proportional to raw conductance. Conditional on J, include each other label i independently with probability q_i. Indeed, for a nonempty set S the mixture assigns weight proportional to |S|∏_(i∈S)q_i∏_(i∉S)(1−q_i), which equals the coefficient law multiplied by the w_i. If some labels are excluded by conditioning, just restrict the forced-label pool to the remaining labels and retain their q_i. In particular, doubling the conductance of one already strong edge need not double its chance of being the forced label.

An exact family of unequal shores is obtained for n≥3 by taking G₁=(η/2)P+εvvᵀ, G₂=(η/2)P−εvvᵀ with P the projection off constants and v any nonzero zero-sum vector. For sufficiently small nonzero ε, both inverses on the zero-sum space are still clique Laplacians with strictly negative off-diagonal entries, by continuity at the ordinary clique. Neither need be isotropic, while their sum is exactly ηP. The [Petersen marked-port distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md) is literal here: every named seam-only test can miss the anisotropy, yet measuring a resistance on either shore distinguishes it.
