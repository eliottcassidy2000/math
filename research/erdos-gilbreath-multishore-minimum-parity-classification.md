# Three size-three shores restore exact parity uniformity

The [two-shore parity exception](https://github.com/eliottcassidy2000/abstract-structures/blob/eb3304e92059e56217200244563090e92c15aaca/abstract-concepts/minimum-shore-permutation-tree-parity-classification.md) extends to any shore partition by the [name-resolved minimum lift law](https://github.com/eliottcassidy2000/math/blob/440cf77bdb03d41e5a4ac05999935fdbef3f7349/research/erdos-gilbreath-permutation-shore-named-lift-law.md). There are exactly two kinds of exceptions to uniform parity at the minimum, conditional on any fixed simple quotient tree:

1. Exactly one size-three shore and no size-two shore.
2. Exactly two size-three shores and no shore of size 2, 4, 5, or 6.

The theorem is for partitions with at least two nonempty shores. In the first exception only the size-three shore carries a bias; in the second only the coupled characters of its two size-three shores carry a bias. In particular **3+3+1 is biased, 3+3+4 is uniform, 3+3+7 is biased, and any split with three or more size-three shores is uniform.**

## Proof

For shore i let n_i be its size, B_i a readout mask of marked labels, r_i=|B_i|, and d_i the number of edges of the fixed quotient tree incident to a crossing of that shore. The total edit parity in each shore is d_i mod 2 because an internal swap touches two names and a crossing touches one. Thus the allowed coset is fixed. Write μ_i=1−2r_i/n_i. If K=n!/prod(n_i!) is the number of fibers, any character has expectation

    D^K ∏_i μ_i^d_i,

where D is the signed tree cofactor divided by the ordinary tree cofactor on one Cartesian fiber. This uses uniform independent pair labels within each crossing type. The signed fiber Laplacian is the Kronecker sum of the signed shore Laplacians; signing an edge means using the product of its two endpoint label signs as its weight. A cofactor vanishes iff there is a nonconstant null vector. To test uniformity on the shore coset consider the mask up to complement independently in each shore.

A nontrivial mask on any shore of size ≥4 forces an internal null mode by the [full permutation parity theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/974c2edd7e85cc6e367285619ffeba2294a5b9de/abstract-concepts/full-permutation-repair-tree-uniform-named-prime-parity.md): tensor with constants elsewhere. A marked size-two shore has μ=0, and d_i>0 since a connected quotient tree cannot keep a proper shore's position set fixed.

It remains to inspect masks nontrivial only on size-three shores. A marked size-three shore has spectrum {0,−2,1,1,−3,−3}; an unmarked size-two or size-three shore offers the canceling mode 2 or 3. If at least three size-three shores are marked, take −2+1+1=0. Thus surviving characters mark *all* size-three shores and there are either one or two of them. All others are unmarked and have only nonnegative eigenvalues.

With one signed size-three shore and no size-two shore, every nonzero unsigned eigenvalue on another shore is ≥4, so there is no further cancellation. With two signed size-three shores, there are no opposite nonzero signed eigenvalues between them. Their most negative combined eigenvalue is −6. A size-four, size-five or size-six shore offers respectively the ordinary standard mode 4,5,6, canceling respectively −2−2, −2−3, −3−3. If none is present, all ordinary nonzero eigenvalues are ≥7 and the cofactor cannot vanish. In every surviving case the lift factors are nonzero as well. The ordinary spectral gap used here is the shore size, via the standard [random-transposition content spectrum](https://www.imo.universite-paris-saclay.fr/~pierre-loic.meliot/symmetric/texts/Diaconis%2C%20Shahshahani%20-%20Generating%20a%20random%20permutation%20with%20random%20transpositions.pdf).

The result concerns the model at minimum crossing, not a prime-run theorem.
