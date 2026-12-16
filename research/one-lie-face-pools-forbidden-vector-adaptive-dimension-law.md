# Adaptive one-lie budgets with one missing syndrome

**Proved.** Let V be an n-dimensional binary vector space, n>=3. The target is distinguish zero from any nonzero input except for one specified excluded vector w. A report is one linear form, and at most one report is wrong. Then the exact adaptive budgets are:

| Interface | Budget |
| --- | ---: |
| Each nonzero form has two separately readable copies | n+1 |
| Each nonzero form can be used at most once | n+2 |

The first lower bound allows unlimited rereads. This removes the finite enumeration from the [Petersen n=5 proof](https://github.com/eliottcassidy2000/math/blob/8685a528c56ac4d4a350dd51709283a30d277b31/research/petersen-face-pool-one-lie-complement-feedback.md). Credit the follow-up observation in the research discussion: the fifth-positive branch, not merely the all-zero branch, forces a physical repeat. The atlas supplies the [projective face incidence](https://github.com/eliottcassidy2000/abstract-structures/blob/f9047cf115b2de83dbcdd5abe417ce9707a18dd1/abstract-concepts/petersen-hemi-dodecahedron-seven-face-pools.md). This is an abstract linear evaluation model; the required forms must be available.

## Forced prefix and forced repeat

On an all-zero path with only one query left, no rival can still be alive. Indeed it can give some final answer, and zero can give either answer because its lie is unused. Thus before the final query, the truth word of every allowed nonzero input must have Hamming weight at least two.

With n-1 forms, this cannot hold: at rank at most n-2 the kernel has at least four points, and at rank n-1 the map is onto, so a singleton output has two preimages and cannot be hidden by excluding just w. This proves at least n+1 queries.

Now suppose n+1 queries suffice. The first n forms on the all-zero path must have kernel contained in {0,w}. Rank n would be onto and send n distinct nonzero inputs to singleton words, at least one allowed. So their rank is n-1 and their kernel is the line spanned by w. The image is a hyperplane with no singleton words, necessarily the even-weight code of length n. This also shows that an early terminal verdict on this path cannot bypass the argument.

Consider the branch whose first n reports consist of n-1 zeros followed by one. At entry to the final query, zero has spent its lie. The live rivals are the two preimages of each of the n-1 weight-two words e_i+e_n, all of which have also spent the lie. The last form must evaluate to one on every such preimage. Since both preimages survive, the last form annihilates w. The words e_i+e_n form a basis of the even code; their readings uniquely determine the last form on V/<w>. That form is exactly the nth form, so a one-copy strategy cannot finish in n+1. The n=2 exception is noted below.

## Upper strategies

For n>=3, take n-1 coordinate forms of the quotient V/<w> and their sum. These are n distinct forms, and their words are even. On all-zero reports, answer zero. On weight at least two, answer nonzero. On weight one, every candidate has spent its lie: zero did so at that positive position, and the only possible nonzero truth words have weight two including that position. Reread its form f to settle the verdict in n+1.

Without a repeat, choose a form g with g(w)=1. Both g and g+f are fresh (all earlier forms annihilate w), they are distinct, and their XOR gives f. Since the error is already spent, this finishes in n+2.

For n=2 the even-code argument forces all three queries on the branch 01 to use the same quotient form, so two-copy access cannot finish in three. Its exact budget is four: use that quotient form twice (agreement settles the answer), and on disagreement use the two other forms, whose XOR recovers the quotient form with the lie spent. The same four-read budget is impossible in the one-copy interface because there are only three nonzero forms. With one-copy access the n=2 problem is impossible: querying all three forms yields two rivals of weight two, so even fixed full data do not separate a single lie. This small exception also clarifies why distinctness of the n-form parity bank matters.

In the Petersen instance the quotient dimension is four; separate complementary subsets give the needed second copy, not a new noiseless bit. The antipodal seam for arbitrary edge patterns remains unobserved.
