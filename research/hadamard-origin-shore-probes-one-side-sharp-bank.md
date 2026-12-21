# One shore suffices, and its named pair bank is sharp

Use [the exact named matching law](https://github.com/eliottcassidy2000/math/blob/2b64b45af3b46fd8945f173cbf91a46c4e57a1ae/research/lagrange-named-seam-sampler-exact-resistance-criterion.md) and [the marked origin formula](https://github.com/eliottcassidy2000/math/blob/8750be24605f82b73cea9b01188828b8382ab57c/research/nemenyi-retirement-origin-probe-identifies-anisotropic-shores.md). Suppose there are a paired boundary labels, known positive conductances, and the exact matching-seam law is already given (without introducing the origin into that measurement). The two resistance matrices can be identified with marked origin reports on **only one shore**. Exactly binom(a,2) independent scalar pair reads are necessary and sufficient in the following fixed linear-read model.

## Reads

Write S=R_left+R_right. In the seam-only tree law the exact singleton and doubleton probabilities have the ratio
```
P(exact matching names {i,j}) / [w_j P(exact matching name {i})] = S(i,j).
```
The singleton forces two spanning shore trees. With two edges, exactly one shore must split into two components separating i,j; the two possibilities contribute the two resistance terms. Thus the given seam law reads the sum exactly, not only an isotropy statistic.

Condition the marked-origin sample on no matching edges. On just the left shore let p₁ and p₂ denote its probabilities of exactly one and exactly two spokes, respectively; store p₁ once from the given normalization read. For a collection B of unordered pairs, the probability of an exact two-spoke set in B divided by p₁, times the known total spoke conductance W, is
```
sum_(ij in B) w_i w_j R_left(i,j).
```
Indeed p₁=W·τ/Z; the numerator is sum_(ij in B) w_i w_j τ R_left(i,j)/Z. Singleton B read all entries on the left, then subtract from S for the right. Equivalently use ratios against one named singleton. The claimed budget counts these normalized linear pair reads, not the shared calibration p₁ or distributions from higher spoke counts.

## Sharpness

The admissible boundary resistance matrices contain an open neighborhood of the resistance matrix of a complete conductance graph. For a symmetric zero-diagonal matrix R let P=I−11ᵗ/a and K⁺=−PRP/2 on the zero-sum space. If K⁺ is positive definite there and its inverse K has strictly negative off-diagonal entries, K is the response of a complete boundary conductance graph with edge weights −K_ij. These strict conditions hold at the isotropic choice and persist under small arbitrary symmetric zero-diagonal perturbations. The reconstruction returns the original R: the differences e_i−e_j annihilate the centering corrections.

Now fix the seam data at S=2R₀ for such an isotropic R₀. For any small perturbation D, both R₀+D and R₀−D are realized, with identical seam data. Fewer than binom(a,2) normalized linear pair reads have a nonzero common kernel in this space. Choose D there. The reports cannot distinguish this pair from the unperturbed one. This lower bound also applies along an adaptive exact-real transcript if each query is a linear pair read: take the kernel of the linear forms the algorithm selected on the isotropic input, and the identical answers force the same sequence of choices. It makes no assertion about unrestricted nonlinear statistics or about finite samples of rare events.
