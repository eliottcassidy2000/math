# Coherent trace-one weights in a growing unramified tower

This answers the retraction question raised by the [coherent quartet tower](https://github.com/eliottcassidy2000/math/blob/30459a23eace691ed61cea8c313d98fb0523d193/research/project11-named-quartet-coherent-unramified-tower.md). Let O_i be nested unramified Witt DVRs, with every relative degree p, and let O_∞ be the p-adic completion of their union.

**A synchronized weighted read exists.** For every i choose a unit t_i∈O_i with Tr_(i/i−1)(t_i)=1. The residue field trace is onto by separability, so a trace-one residue lifts to a unit with unit trace; divide by its trace in O_(i−1). Put w_i=t_1⋯t_i, all products embedded in O_i. By trace transitivity,
```
Tr_(i/i−1)(w_i)=w_(i−1).
```
Hence the readings r_i(x)=Tr_(i/0)(w_i x) agree on common inputs and give one O_0-linear retraction r:O_∞→O_0. Indeed all traces and weights are integral, so it is 1-Lipschitz and extends continuously to the completion. Retractions to any intermediate O_j use the product of just the intervening weights, so the whole system composes. Once a trace-one rule is fixed in the chosen tower, no independent repair choice is required for each input being compared. Any chosen base functional that distinguishes the already named base elements can thus be composed with this retraction without collapsing them.

**A single finite-field weight cannot be reused.** If w lies in O_j, then for i≥j its weight read on a base input is p^(i−j)Tr_(j/0)(w) times that input; it cannot stay a retraction. In fact the same obstruction rules out a common integral w∈O_∞ whose reduction modulo p equals all the w_i under the natural embeddings: the residue of w comes from some finite stage, but each residue weight must have trace one downwards, and the trace of a fixed element one step higher is zero modulo p. The coherent mark is therefore *trace-compatible* data, not one element lifted by inclusion.

**Equivariance obstruction.** No O_0-linear retraction on even the first wild layer can commute with the relative Frobenius acting trivially on O_0. Modulo p, the relative difference operator δ has image the trace-zero hyperplane, by rank p−1 and trace transitivity. It contains 1 because the extension degree is p. Any invariant functional annihilates im δ, so it sends 1 to zero modulo p, contradicting the retraction property. A synchronized weighted read retains values but its frame cannot be ignored or averaged into an invariant one. This does not prove that the specific singular-pair output remains separable under a new normalization or a cross-prime comparison.

This is the same distinction as [fixed known boundary vs global Gilbreath recovery](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md): a retained frame can support exact projection, but the existence of a projection is not the missing bound on the infinite prime wall.
