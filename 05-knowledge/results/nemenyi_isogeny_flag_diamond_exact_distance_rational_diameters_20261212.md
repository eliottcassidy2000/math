# Exact diamond distances for marked isogeny routes

[Euler's local diamonds](https://github.com/eliottcassidy2000/math/blob/d551f9df77198d9178470e34d3a7b1b258722e5c/05-knowledge/results/euler_same_prime_isogeny_diamonds_and_flag_counts_20261212.md) and [Hardy's tree walks](https://github.com/eliottcassidy2000/math/blob/a180be352a85b773532b217189a4e14aaec0905e/05-knowledge/results/hardy_same_prime_isogeny_flag_tree_bridges_20261212.md) identify routes to one fixed marked quotient map. The following metric adds the precise cost between any two routes and shows how the [rational ball, edge tube, and apartment cases](https://github.com/eliottcassidy2000/math/blob/7ed07236c8f7367e350183463cd8bdce606f9144/05-knowledge/results/hadamard_rational_same_prime_isogeny_flags_ball_edge_apartment_20261212.md) differ. It counts local changes of factorizations, not target isomorphism classes.

## Pointwise geodesic rule

For any tree, let X and Y be walks of the same length m with the same fixed endpoints. Adjacent routes replace one backtrack a,b,a by a,c,a. Their exact route distance is
\[
D(X,Y)=\frac12\sum_{t=1}^{m-1} d_{\rm tree}(X_t,Y_t).
\]
This is the fixed-endpoint tree case of graph-homomorphism reconfiguration (see [Wrochna's general framework](https://arxiv.org/abs/1408.2812)); the following argument gives a direct local algorithm for this metric.

The right side is a lower bound since one move changes one coordinate by tree distance two. Each pointwise distance is even, since the two walkers start at the same vertex in a bipartite tree. As long as the maximum pointwise distance d is positive, look at the indices attaining it. At such an index t, call a neighboring time u obstructing if X_u is not the first neighbor toward Y_t on the geodesic from X_t. Then X_u is a step farther from Y_t. To avoid exceeding the global maximum d at u, Y_u must take the first step toward X_u; the distance at u is exactly d. Moreover the geodesic from X_u to Y_u starts toward X_t, so u is obstructing t but not conversely.

The obstruction arrows lie on a finite line, have no oppositely directed pair, and therefore have a sink. At a sink, both walk neighbors X_(t−1), X_(t+1) equal the first vertex on the geodesic to Y_t; the endpoints cannot be sinks at positive distance because they match. Replace X_t by the second vertex on that geodesic, a valid diamond move, lowering the pointwise sum by two. Iteration reaches Y at the lower bound. Every intermediate value at a time t lies on the geodesic between its original and final values. In particular an ambient shortest route can remain entirely inside any subtree containing both original routes, including a Frobenius-fixed subtree.

## Diameters

For closed m=2n walks about a root, every height is at most H(t)=min(t,2n−t). The triangle inequality gives D≤∑H(t)=n². The unrestricted tree attains this with two routes going straight out and back, starting in different branches. Equality forces both heights to hit H(t) at every time and the two rays to diverge at the root. On the (ell+1)-regular tree there are (ell+1)ell^(2n−1)/2 unordered diametral pairs, for n≥1.

For the three rational subtrees write R for the radius in the cited rational-flag result, with root at the center of the ball, an endpoint of the core edge, or a point of the apartment. Set d=max(n−R,0). The exact diameters are
\[
\begin{array}{c|c}
\text{inert ball, } R\ge1 & n^2-d(d+1)\\
\text{ramified edge tube} & n^2-d^2\\
\text{split apartment tube} & n^2 .
\end{array}
\]
A radius-zero ball has no positive-length routes. A radius-zero edge has only one such route for each n.

To see these formulas, for a branch of maximum length R≥1 use the largest height h_R(t)≤min(H(t),R) of the same parity as t. The function h_R is itself realized by a walk along any maximal branch (it alternates at the cap). Its sum is n²−d(d+1): at height R+j the loss is 2 ceil(j/2), counted twice except at the peak, and summing this loss gives d(d+1). In the ball two distinct branches achieve twice the cap pointwise. In the edge tube there is one branch through the other endpoint of height R+1 and all others have height R. Heights in the same long branch give distance at most 2h_(R+1)−2, since the first edge is shared. This is no more than h_(R+1)+h_R since the caps at equal parity differ by at most two. Opposite long and short branches achieve h_(R+1)+h_R simultaneously, whose half-sum gives the stated n²−d². The two opposite apartment rays attain the unrestricted bound without leaving the rational subtree.

Thus at R=1, n=4, the three costs are **4, 7, 16**, even though the first rational choice count does not distinguish these geometries.

## Average distance and checks

In the unrestricted homogeneous tree the difference between half the sum of the two height areas and D is exactly the sum of the depths of their common ancestors at each time. For independent uniform root bridges, conditional on their heights, the vertices at each time are independent uniform at their respective levels by root symmetry. The probability the first k≥1 edges agree is at most 1/((ell+1)ell^(k−1)). Thus the expected loss is at most (2n−1)ell/((ell+1)(ell−1)), in particular negligible on the n^(3/2) area scale. No independence across times is needed.

Breadth-first search verified all 2,365,368 unordered route pairs on the degree-three and degree-four trees for n=1,…,4, including the number of diametral pairs. A separate product-walk dynamic program (advance both walkers one step and add half their new distance) reproduced the rational diameter formulas for 66 shape, cap, and length cases at ell=2, including all three shapes through n=6.
