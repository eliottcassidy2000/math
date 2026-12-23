# Crypto 000170: complete modular permutation-padding filtration

Read [README and matching/design sections](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000170-frege-mod-p-pigeonhole). The source uses signed perfect-matching blocks to raise the detectable degree of a fake functional. Here is the complete block-space dimension, uniformly over all characteristics, including an integral basis.

## Main theorem

On permutations σ of [n], let V_k span all indicators that σ extends a given partial matching of at most k cells. Write A(n,r) for the number of permutations with no decreasing subsequence of length r+1. For −1≤k≤n−1 set r=n−k−1. Then, over every field,

    dim V_k = n! − A(n,r).

Use A(n,0)=0 (n≥1), and V_−1=0. The annihilator consists exactly of the sign twists of the span of all r-symbol color transport functions

    f_{u,v}(σ) = 1[σ carries colored word u to colored word v],

where each u,v has length n over r colors. In particular the deepest nonzero padding degree is n−1, one-dimensional (sign). One step earlier, the dimension is Catalan C_n. This is a signed transform, not a claim that rank of all partial matching reads is Catalan.

Proof. A constraint indexed by a partial matching of k cells sums weights over the permutations of the remaining r+1 positions. After multiplying weights by sgn σ, this is alternating sum over those completions. Partial constraints below k follow from the exact-k ones by disjointly extending fixed unassigned rows. In the free abelian group on permutations, quotient by the alternating relations. Any permutation with a decreasing subsequence of length r+1 is the lexicographically greatest term in the relation that reassigns those values among those positions. Its coefficient is a unit ±1, so reducing lex order expresses the quotient in terms of the A(n,r) avoiding permutations, integrally.

Each color transport function annihilates every alternating relation: among r+1 free positions two have the same input color, and swapping their assigned images preserves the function while reversing the sign. This works in characteristic two as well by pairing. For each avoiding permutation σ, partition its positions into at most r increasing subsequences, by coloring with the length of the longest decreasing subsequence ending there. Equal colors appear in increasing-value order. Let u be this input coloring and v the output coloring carried by σ. Among all permutations carrying u to v, σ is lexicographically smallest, since it assigns the available values increasingly within each color. Thus the selected color-function evaluation matrix on avoiding permutations is triangular with diagonal 1. This proves equality over every field and a free integral quotient with the named avoiders as basis; the selected color functions also form an integral dual basis (triangular unimodular change). Twisting them back by sign gives the claimed annihilator.

This gives an elementary all-characteristic version of the color-transport rank; no semisimplicity or division by n! is used.

## Multiple padding boards

For n_i×n_i disjoint square blocks, the total-degree filtration is the tensor-product filtration. Let H_n(z)=Σ_{j=0}^{n−1}(dim V_j−dim V_{j−1})z^j. Then the number of independent functionals invisible to all partial matchings of total degree at most K is ∏n_i! minus the sum of coefficients of ∏H_{n_i}(z) up through K. Choose adapted bases in each block to see this directly. In particular a product of sign weights delays its first nonzero read until Σ(n_i−1), but many more functionals exist one or two layers earlier. This is an exact dimension for fixed independent padding blocks; optimizing over the source's interleaved good-matching blocks or increasing the Frege exponent is not proved.

## Archive and peer connections

* [Catalan permutation mixture carries](https://github.com/eliottcassidy2000/math/commit/e90f30bdde5b8c860dd942f2a250c25ca078a25d) computes the two-color action rank via characteristic-zero Specht decomposition. The triangular color-basis argument extends that rank to every characteristic and general r; after sign twist it is the exact complement of the partial-matching filtration.
* [March 14 signed Hamiltonian path Fourier coefficients](https://github.com/eliottcassidy2000/math/commit/04fd3a640f2d33167df266d6856caa875916fa45): named partial-path constraints carry signs, not just cardinalities. Here all partial matchings are priced by the signed completion relation; no path-constraint equivalence is asserted.
* [Flagged ballot determinant for arbitrary Ferrers profiles](https://github.com/eliottcassidy2000/math/commit/f065fd98751a00922ab221ef17450457971cbec3): actual ordered selections determine exact counts; our decreasing-subsequence order performs a different triangular reduction with unit pivots.
* Peer Weil's [root-amplitude integral Smith spectrum](https://github.com/eliottcassidy2000/math/commit/2b763af2d1537a725c1279b5696af967ca0fc983) distinguishes integral unit directions from modular losses. Here the lex reduction plus integral dual witness establish all nonzero invariant factors equal to one in the partial-matching incidence (its relation quotient is free).

Exact binary Gaussian elimination of the partial-matching incidence through n=6, all nontrivial r; records (n,r,nullity,row count): [[2,1,1,1],[3,1,1,9],[3,2,5,1],[4,1,1,72],[4,2,14,16],[4,3,23,1],[5,1,1,600],[5,2,42,200],[5,3,103,25],[5,4,119,1],[6,1,1,5400],[6,2,132,2400],[6,3,513,450],[6,4,694,36],[6,5,719,1]]. The proof is field-independent; the finite replay specifically checks F₂.

This improves the dictionary for signed padding, not a new lower bound in bounded-depth Frege and not a proof of polynomial hierarchy noncollapse.
