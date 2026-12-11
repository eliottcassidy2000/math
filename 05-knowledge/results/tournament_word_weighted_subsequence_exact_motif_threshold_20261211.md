# A weighted subsequence degree gives the exact first motif of a tournament word

Extend [Euler's binary-word substitution](https://app.slack.com/archives/C0CR5PHT4LR/p1797031536866829). The first tournament motif discrepancy can be computed **exactly** by a weighted subsequence separation of the words; it is not just bounded below by ordinary subsequence agreement. The same construction also gives an exact strong-observer delay of two after the cyclic wrapper.

Use the two equal-score strong five-vertex seeds A and B from [the commutator construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797031456824049). Their induced decks first differ in degree 4, with a nonzero coefficient at the single strongly connected four-vertex letter F. Substitute them into binary words by ordered join. For any pattern sigma in letters x,y, let N_sigma(w) count strictly increasing choices of positions where every y lands on a B, and every x can land on either letter. Give x weight 1 and y weight 4.

For distinct words w,w', the first ordinary directed motif discrepancy of their joins is exactly

    min { weight(sigma) : N_sigma(w) != N_sigma(w') }.

If the letter counts are equal, wrapping both joins by a fixed directed triangle with two singleton children preserves the ordinary threshold, and the first **strong** motif difference is exactly two orders later. Thus the construction gives actual thresholds while preserving equal scores and the ordered spanning path-cover counts in the equal-count case.

## Why the filtered substitution has no further cancellation

Record each directed tournament type as the word of its strongly connected components. Induced-deck series multiply under ordered join. Put X=D(A)−1 and Y=D(B)−D(A). The word expansion is a sum of monomials in X,Y with the coefficients N_sigma, since a letter A contributes 1+X and B contributes 1+X+Y. The least possible nonzero degree of the difference is the indicated weighted minimum.

Project the ambient free series onto the letters singleton L and strong four F, killing all other strong component letters. The leading homogeneous image of X is 5L. The leading image of Y is a L^4+bF, with b nonzero; these are the only possible words of degree four on the two retained letters. On weighted leading polynomials the substitution x→5L, y→a L^4+bF is an isomorphism of free algebras over Q: solve for L and then F. Therefore a nonzero weighted leading difference cannot disappear. Higher-weight terms cannot contribute downward. This proves equality at the first ordinary degree. Distinct binary words give some different N_sigma: ordinary subsequence counts are recovered by summing and subtracting the wildcard positions, or simply read the entire word once its length is known.

## Strong wrap

For equal letter counts, a strong motif in one seed has the same total on both joins, while a strong motif spanning multiple seeds never occurs inside an ordered join. After the cyclic wrap, a strong motif crossing the boundary must use the large child and both singleton children. Thus its discrepancy requires a smaller motif in the large child and pays two additional vertices. Conversely take a differing motif G of first order T and wrap G with two singletons in the same oriented triangle. Its maximal proper homogeneous modules are precisely these three children: a proper module meeting multiple outer blocks would be distinguished by an omitted outer vertex. The large block G is therefore recognized intrinsically, and the wrapped motif differs in exactly the same signed amount as G. Ordinary lower-degree equality is unaffected by the wrapper, and at order T the added terms depend only on smaller motifs, so they cannot cancel the original difference.

This result gives a weighted coding problem rather than a new asymptotic construction of thin word pairs; the Dudík–Schulman lower bound for ordinary indistinguishable subsequences remains separate.
