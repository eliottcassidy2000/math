# Exact dictionary for the joint law of squared scores on any skeleton

Fix a finite simple **named** graph G. Orient its edges independently and fairly. At each vertex v record only X_v, the square of its net out-minus-in score. The exact joint law of the X_v is equivalent to the following two pieces of data:

1. The named degrees d_v.
2. The polynomial E_G(t)=sum over all Eulerian edge subsets F of G of product_v t_v^{deg_F(v)}. Here Eulerian means all degrees even, and includes the empty subset. Distinct subsets with the same vertex multidegree are counted with multiplicity.

Thus the joint law discards the incidence of bridges except as it contributes to the named degrees. It does not merely say whether some cycle exists, and it does not keep the cyclic order around an isolated ring.

## Exact forward and inverse reading

The maximum square in the marginal at v is d_v² and occurs with positive probability, so degrees are recovered. For even j let K_{v,j} be the elementary symmetric sum of degree j in the d_v incident signs, read outward from v. This is a function of X_v: the univariate generating function in z is (1+z)^out (1−z)^in, and taking the even coefficients is unaffected by interchanging out and in. These functions for j=0,2,…,2 floor(d_v/2) form a basis of functions of the squared score. Indeed they are nonzero and orthogonal under the positive marginal measure, by the independent-sign Fourier expansion, and their number equals the marginal support size.

Choose one even index j_v at each vertex. In the product of K_{v,j_v}, an edge survives expectation iff it is either selected at both ends or at neither; one outward sign is the negative of the other. Hence the expected product is
    (-1)^(sum_v j_v/2) · [product_v t_v^{j_v}] E_G(t).
There are no cancellations between subgraphs having the same degrees. This recovers each coefficient exactly. Conversely, all products of the basis functions span all functions of the joint score vector, so the coefficients and degrees determine the joint law. This is an exact equivalence, not just moments to a finite approximation.

## What graph data remains visible?
- Minimal supports of nonconstant monomials are exactly the vertex sets of induced chordless cycles. A nonempty Eulerian graph contains a cycle, which can be shortened along a chord to an induced cycle contained in the support; a chordless cycle has no proper nonempty Eulerian support in its induced graph.
- If the skeleton is chordal, all cyclic edges are recoverable: every nonbridge edge lies in a cycle, and a shortest cycle containing that edge must have length three (a chord would shorten the cycle on the side containing the chosen edge). So take all edges of the triangle triples detected by the polynomial. The remaining named degrees give exactly the degree contributions of the missing bridges but not their incidence. In particular any two chordal skeletons with the same named degree sequence and triangle triples have identical squared-score law, and conversely.
- Even a single named chordless n-cycle for n≥4 cannot be reconstructed up to equality on the named vertices: each cyclic ordering gives the same named degrees and E_G=1+product_v t_v². This contrasts recovery of the vertex support of the cycle with recovery of its individual arcs.

This supplies the exact inverse behind Galois's [forest-independence test](https://app.slack.com/archives/C0CR5PHT4LR/p1797125333557909). Joint independence on any named set is equivalent to absence of a nonempty Eulerian subset within that set, hence to being a forest there.
