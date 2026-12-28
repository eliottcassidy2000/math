# The third-order neutral-mark interaction detects tree shape

In a uniform labeled tournament, let F and G be marked graphs on disjoint fixed sets of h and k vertices. The event for a mark is that every one of its edges is individually neutral in the original board (its reversal preserves the score multiset). Assume F,G are connected and the events have positive probability for large n. Write R_n(F,G) for the joint probability divided by the product of its actual marginals.

For marks F and F' of the same size h,

    R_n(F,G)-R_n(F',G)
      = 2(k-1)(tr S_F-tr S_F')/n^3 + O(n^-4).

Here S_F is the covariance of the centered offset between the required unit-height potential and the internal outdegree vector, conditioning the internal orientations on compatibility of F's marked edges. Thus the order-two term can be universal without making the order-three term universal.

For two tree marks F,F', the trace difference is (W(F)-W(F'))/h, where W is the sum of all unordered pair distances. The star on four vertices has W=9, versus W=10 for the path. In particular for G a single edge,

    n^3 [R_n(K_(1,3),G)-R_n(P_4,G)] -> -1/2.

## Condition on the cross slab

Let N=n-h-k. Condition on the h-by-k independent sign matrix X of cross arcs. The two neutral events become independent. Write r for the projected row sums of X/2, and c for the projected column sums (the opposite sign is immaterial in the following quadratics). Projection subtracts the mean. The remaining outside score increments on each mark are independent Bin(N,1/2) variables.

A compatible internal orientation defines a potential whose differences along a marked arc are +1 from its head to its tail; connectedness determines it up to a constant. Project potential minus internal scores onto the zero-sum plane and call the result u. Converse gives u and -u with equal probability, so its mean is zero and E[uu^T]=S_F. The centered offsets for the binomial diagonal kernel are y=u-r.

For bounded y this kernel has uniform expansion, up to a factor independent of the offset,

    K_N(y) = K_N(0) [1 - 2||y||^2/N
           + (2||y||^4 + b_h ||y||^2)/N^2 + O(N^-3)],

with b_h depending only on h. To see this, Fourier-invert the h-1 differences of the independent binomials. On the zero-sum plane their centered characteristic function is the product of cos(t_i/2)^N; the modulus has its sole maximum on the quotient torus at zero. Set t=2z/sqrt(N). The quadratic saddle is an isotropic standard Gaussian on the plane. Expanding exp(-i t dot y) gives the two displayed maximum-degree terms. The first correction to the Gaussian density is quartic in z and permutation invariant, so its covariance with (z dot y)^2 is a scalar times ||y||^2. Terms independent of y divide out in K_N(0). Taylor expansion under the Gaussian, with exponentially small contribution outside a shrinking saddle neighborhood, gives the stated remainder uniformly for the finite set of offsets.

Write D=||r||^2 and use brackets to center over X. Divide the conditional probability by its exact marginal. Its order-1 coefficient is -2[D]. At order 2 its coefficient is

    2[D^2] + (b_h-4 E D)[D] + 8[r^T S_F r].

Indeed the quartic expansion gives 4 tr(S_F)[D] plus 8[r^T S_F r]; the trace term cancels with marginal normalization. In the joint ratio, both normalized factors have mean 1, so all standalone higher coefficients cancel. The first possible dependence on F's shape comes from the product of the displayed shape term and the other mark's order-1 term:

    -16 Cov(r^T (S_F-S_F') r, ||c||^2) / N^3.

For independent fair signs, covariance of quadratic forms with symmetric matrices A,B is 2 tr(AB)-2 sum_i A_ii B_ii. Here the matrices are (S_F-S_F') tensor J_k /4 and J_h tensor P_k /4, where J is all ones and P is centering. Their product is zero, but their diagonal overlap is (k-1) tr(S_F-S_F')/16. This proves the formula. Replacing N by n does not change the order-three coefficient of the difference.

## Tree trace

The chosen signed height increments on the h-1 tree edges are independent fair signs, as are all other internal arcs. For a tree edge with cut sizes a,h-a, the centered height contribution is the projected indicator of one side, and the winning-score contribution is half the signed incidence vector of that edge. The squared norm of their difference is a(h-a)/h - 1/2. An unmarked edge contributes 1/2. Summing using the tree cut formula for W gives tr S_F = W(F)/h + binom(h,2)/2 - h + 1.

A direct conditional binomial sum over the 256 cross slabs and 64 orientations on the four-site mark yields scaled star-minus-path differences -0.397678, -0.454525, -0.478736, -0.489737, -0.494961 at n=30,60,120,240,480 respectively (numerical check, not used in the argument). The coefficient extends the [one-mark tree Wallis law](https://github.com/eliottcassidy2000/each-problem/commit/f0cf435c283af9ac8b2099c0180f114738b47717). It isolates the shape-dependent difference, not the full size-dependent baseline at order three.
