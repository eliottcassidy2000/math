# Name-resolved lift law at the permutation shore boundary

The [Johnson contraction and sharp minimum](https://github.com/eliottcassidy2000/math/blob/1df6be9ce10dbde80cdbfcc5b672a9df667555a0/research/shannon-permutation-fence-balanced-shore-support-and-minimum.md) can retain all individual swap labels, even for more than two shores.

Split n labels into any nonempty shores of sizes n_i. Let s=prod(n_i!), k=n!/s. A quotient state is the ordered partition of the positions by shore. Quotient adjacency swaps one position from shore i and one from shore j. Each quotient vertex carries the same internal graph H, the Cartesian product of the full swap graphs on the individual shores. Weight each original swap by its named label-pair weight w_ab and mark cross-shore swaps with z. Then the entire coefficient at the minimum k−1 cross-swaps is

    [z^(k−1)] T(w;z) = T_H(w)^k T_Q(c),
    c_ij = (s/(n_i n_j)) Σ_(a∈i,b∈j) w_ab.

Here T is a weighted spanning-tree polynomial, and the quotient assigns weight c_ij to each simple edge of type ij. At equality the tree consists precisely of one tree in each fiber and a lifted quotient tree. Between two specific neighboring quotient vertices, the two swapped positions are unique. In the source fiber, prescribing labels a,b in those positions leaves s/(n_i n_j) permutations; each gives exactly one lift of the edge. Summing those parallel edge weights gives c_ij. This also proves the factorization with zero weights, as a polynomial.

For uniform original trees conditional on minimum crossing, conditional even on the complete simple quotient tree and all the internal trees, the cross-pair labels are independent, uniform within the type of their quotient edges. In particular for two shores there is only one type, so the entire cross-pair inventory is multinomial and independent of both the internal inventory and the quotient tree. With three or more shores, the unconditional law is instead a mixture indexed by the quotient type inventory. This is information that the [laminar class sums](https://github.com/eliottcassidy2000/math/blob/b2f88752ce758082cbd370c69f05760d3f732f41/research/gilbreath-laminar-permutation-repair-tree-law.md) do not record: they aggregate before choosing the actual pair.

## Two versus three

Here J(5,2) has ten vertices. At equality nine cross-pair labels are independent uniform draws from six pairs. The number of within-size-two swaps is independent of that entire inventory and has distribution **10 + Bin(40,2/5) + Bin(10,1/4)** with independent binomials.

A fiber is K2 □ K3,3. Weight the K2 direction by t; its moving eigenvalue is 2t and the second factor has Laplacian eigenvalues 0,3,3,3,3,6. Cartesian products add the spectra, so the normalized tree polynomial in each fiber is t[(2t+3)/5]^4[(2t+6)/8]. Raise to the tenth power. The fiber has 405000 trees, and the Johnson quotient has 2048000 by its [Laplacian spectrum](https://theoryofcomputing.org/articles/v021a002/v021a002.pdf), so exactly 12^9·2048000·405000^10 trees achieve the boundary. This is an abstract chart, not a claim about consecutive primes.
