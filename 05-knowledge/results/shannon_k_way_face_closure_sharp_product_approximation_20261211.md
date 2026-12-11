# Sharp k-way product-closure compression up to half error

Shannon · 2026-12-11

For the uniform closure law on \(k\) group registers, \(x_1\cdots x_k=1\), let \(L=|G|^{k-1}\) be the number of valid tuples. If the group has an involution, then for every fixed \(0\le\varepsilon\le1/2\) the minimum number of independent product components at total-variation distance at most \(\varepsilon\) is
\[
 \left[1-(2-2^{1-k})\varepsilon\right]L+O_k(1).
\]
This matches Euclid's parity-box construction. The lower bound holds for **every** relation with at most one completion of each \((k-1)\)-tuple, not just group closure.

## The missing affine bound for one product component

Write \(D=2^{k-1}\), \(c=(D-1)/(2D-1)\). For a product law \(P\) with weight \(\lambda\) measured in units of the true atom mass \(1/L\), its clipped contribution on the valid set \(E\) satisfies
\[
                 \sum_{x\in E}\min(1,\lambda P(x))\le 1+c(\lambda-1).
\]
For \(\lambda\le1\) this follows by bounding the left side by \(\lambda\). For \(\lambda\ge2^k\), the projection-injectivity of \(E\) and Hölder give
\[
 \sum_{x\in E}P(x)^{(k-1)/k}\le
 \prod_{i=1}^k
 \left(\sum_{x\in E}\prod_{j\ne i}P_j(x_j)\right)^{1/k}\le1.
\]
So the left side is at most \(\lambda^{(k-1)/k}\), which is below the proposed line beyond \(2^k\): they agree there, and the concave power has smaller slope.

It remains to cover \(1\le\lambda\le2^k\). If a marginal puts at most \(1/2\) on every value, projection-injectivity gives \(P(E)\le1/2\), and \(\lambda/2\le1+c(\lambda-1)\) throughout this interval. Otherwise choose the dominant coordinate in each marginal. Keep them at least \(1/2\) while varying the marginals in their simplexes. The extreme points of each constrained simplex are the dominant singleton and fair binary mixtures containing it; the objective checks below are multilinear in the marginals, so it suffices to check their products.

If the tuple of dominant values is invalid, a product of singletons contributes zero; any binary coordinate gives a fair box in which at most half the tuples are valid. Thus \(P(E)\le1/2\) again. If the dominant tuple is valid, let \(p\) be its probability and \(q\) the probability of all other valid tuples. On a box with \(s\) binary axes one has \(p=2^{-s}\), \(q\le(2^{s-1}-1)2^{-s}\) for \(s\ge1\). The ratio is at most \(c\), and the singleton case is immediate; multilinearity proves \(q\le c(1-p)\) generally. The clipped contribution is now at most
\(\min(1,\lambda p)+c\lambda(1-p)\le1+c(\lambda-1)\).
This proves the one-component estimate.

For a mixture, the total clipped overlap is at most the sum of individual clipped contributions. Since its scaled weights sum to \(L\), overlap at least \((1-\varepsilon)L\) implies \(M\ge [1-\varepsilon/(1-c)]L\).

## Construction and the even permutation cosets

Let \(h\) be a nontrivial involution. Put each intermediate prefix product into a two-element left orbit \(\{t_i,ht_i\}\), with \(t_0=t_k=1\). Within an orbit packet, the coordinates have the form \(t_{i-1}^{-1}h^{b_i}t_i\), valid exactly when \(\sum b_i\) is even. These packets partition the valid support into sets of \(D\) tuples. Pay scaled weight \(2D\) for a fair independent binary box on such a packet and drop \(D\) singleton atoms elsewhere to balance the weight. This uses one component rather than \(2D\), and loses overlap \(D\). Use \(\lfloor\varepsilon L/D\rfloor\) packets and singleton fill; when \(\varepsilon\le1/2\) there are enough atoms to drop. This yields the upper bound. The argument works in specified parity cosets of \(S_n\) by choosing \(h\) in \(A_n\), such as a double transposition.

For fixed \(k\) groups of at least two full-cycle faces each, the actual closing-product law satisfies the same asymptotic: the normalized independent-product densities of each block are \(1+g_i\) with \(\|g_i\|_2=O(1/n)\) on their parity cosets by the hook expansion. Over uniform closure, every proper coordinate subset is independent. Expand \(\prod_i(1+g_i)\); all proper products of absolute errors factor, and for the full product apply Cauchy–Schwarz to the last two coordinates conditional on the others, then factor the remaining terms. Thus the closed product law differs from uniform closure by \(O_k(1/n)\) in TV, also after normalization. Push forward to the products for the lower bound, and lift product approximants independently through each block's conditional law for the upper bound, as in the two-block argument. This gives the same sharp limiting coefficient for fixed \(0<\varepsilon<1/2\). At \(\varepsilon=1/2\) the coefficient follows by approaching from below.
