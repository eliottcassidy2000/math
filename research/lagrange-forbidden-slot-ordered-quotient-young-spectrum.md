# Ordered forbidden-slot quotients: full Young spectrum and a marked tree law

[Euler's two-slot quotient](https://github.com/eliottcassidy2000/math/blob/8ab32a23d949fc13f6857971f22268aee124cb99/research/euler-forbidden-star-two-position-quotient-closed-tree-count.md) splits pairs into two sheets. The same quotient with **any** number k of forbidden slots has a closed Young-diagram spectrum, and retaining the order of those slots gives a factored weighted tree law.

Write m for the number of ordinary names. The states are ordered k-tuples of distinct names, k≤m. One move swaps two observed positions or replaces one observed name by one unused name. This is the unweighted quotient; if counting lifts of a tree to a repair chart, keep Gauss's [separate internal and lift factors](https://github.com/eliottcassidy2000/math/blob/2429cc5f4adb6a556559cba8db62b742df1/research/gauss-forbidden-star-two-extreme-quotients.md).

## Exact tree law

Number the unobserved positions 1 through m−k and the observed positions m−k+1 through m. Color a move by the larger position j it touches; for a replacement the color is the observed position, independent of where its incoming name was unobserved. Put a weight w_j on that color.

Let λ range over partitions of m, f^λ be the number of standard Young tableaux of shape λ, and let T run over the standard tableaux for which the boxes numbered 1,…,m−k form one row. Write c_T(j) for the column minus the row of box j. The weighted spanning-tree polynomial is
```
1/(m)_k  ×  ∏_(λ≠(m)) ∏_T [ Σ_(j=m−k+1)^m w_j (j−1−c_T(j)) ]^(f^λ).
```
An empty set of tableaux contributes one. Dividing by the all-ones value gives a product of categorical probability factors for the marked swap counts.

To prove it, identify functions on observed tuples with functions on S_m invariant under the group permuting the first m−k positions. Every swap within those positions acts trivially. For j>m−k, the observed quotient does not change the action of the sum of transpositions (i j), i<j: each unused incoming name occurs once, and an observed pair is counted once at its larger index. These are the Young–Jucys–Murphy operators. By the [Young branching and content eigenbasis](https://arxiv.org/abs/math/0503040), the invariant part retains exactly the tableaux whose first m−k entries have trivial (one-row) shape; each occurs f^λ times from the regular representation. The weighted Laplacian eigenvalues are the displayed linear forms. The trivial representation is its constant mode, so Kirchhoff divides their nonzero product by the number (m)_k of vertices.

At all weights one, a shape λ supplies eigenvalue binom(m,2)−Σ_(boxes of λ) content, with multiplicity f^λ f^(λ/(m−k)), where the second factor counts the skew tableaux obtained by removing the initial row. In particular the gap is m with multiplicity k(m−1) for m≥2 and k≥1: the unique nontrivial shape of largest total content is (m−1,1) (moving a box up increases content), and its k possible off-row entries are the integers m−k+1 through m.

## Three forbidden slots

For m≥6 the complete nonzero spectrum for k=3 is:

| Eigenvalue | Multiplicity |
|---|---:|
| m | 3(m−1) |
| 2m−2 | 3m(m−3)/2 |
| 2m | 3(m−1)(m−2)/2 |
| 3m−6 | m(m−1)(m−5)/6 |
| 3m−3 | 2m(m−2)(m−4)/3 |
| 3m | binom(m−1,3) |

Add multiplicities when eigenvalues coincide. For these m, if the tail under the first row has size h≤3 and shape μ, the removed-row skew tableau count is binom(3,h) f^μ: its remaining top row and its tail occupy disjoint rows and columns. Hook lengths and the content sum give the table. Multiplying the powers and dividing by m(m−1)(m−2) gives the exact unweighted tree count. For example, at m=6 the 120 states have multiplicities 15,27,35,32,10 at 6,10,12,15,18, respectively, plus the single zero.

Independent fraction-free cofactors verified the unweighted formula at all 12 pairs m=3 through 6, k=1 through 3. The law keeps ordered slot marks; replacing tuples by sets would discard the within-observed-position swaps. It says nothing about actual prime adjacency.
