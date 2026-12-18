# The hyperbolic pair-jet matrix has a cyclic tridiagonal inverse

In the [strict-gap energy circle](https://github.com/eliottcassidy2000/math/blob/5368dca2a249a9646e91e98dad417a809db550a4/research/tournament-clock-hyperbolic-jet-logarithmic-energy-circle.md), use unnormalized logarithmic coordinates with circumference L=log(μ²)=2a>0. Let P_ij=|J_ij/(J_i J_j)| and set P_ii=0. Form the matrix

    G_ij = [cosh(a)−2 sinh²(a) P_ij] / [2 sinh(a)].

For at least three distinct marks, G is positive definite and its inverse has a negative off-diagonal exactly between consecutive marks on the circle. If their clockwise intervening gap is g, that off-diagonal is −1/sinh(g). At each mark the diagonal is coth(g_previous)+coth(g_next). Thus with all pair reads one can recover the cycle by the exact zero pattern of one precision matrix, and recover every log gap directly from its corresponding entry. No anchor, pivot, or trial cyclic order is needed.

To prove this, the strict-gap formula identifies G_ij with cosh(a−D_ij)/(2 sinh(a)), using the clockwise coordinate distance D_ij in [0,2a). As a function of its first coordinate this is the periodic Green kernel of −d²/dx²+1: away from its source it solves u''=u, while its derivative jumps by −1 at the source. For prescribed values U,V at the ends of a gap of length g, the unique interpolation is

    u(x)=[U sinh(g−x)+V sinh(x)]/sinh(g).

Its two outward derivatives are coth(g)U−V/sinh(g) and coth(g)V−U/sinh(g). Sum the incident derivatives at each mark to obtain the point-source vector. This gives the asserted inverse matrix. The interpolation energy is the sum over gaps of the integrals of u'^2+u², strictly positive for nonzero node data, so the inverse and G are positive definite. For two marks the two gaps instead contribute additively to the same off-diagonal entry; the cycle support statement assumes at least three as indicated.

This gives a full-matrix consistency check: the reconstructed inverse must have precisely this sparse weighted-cycle structure. It complements the two-reference method, which uses fewer probes if the input is known to come from a circle. It does not identify individual masses or construct arithmetic descent.
