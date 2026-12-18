# The first failure of cyclic tests for an odd Sylow seam

[Riemann's 13-vertex example](https://github.com/eliottcassidy2000/math/blob/1303b1d26a3c48ed7a07b50cdb96b90db5c8af9c/research/riemann-odd-prime-seam-sylow-fixed-edge.md) is sharp. At odd p, the smallest board supporting an action of a finite p-group P for which every cyclic subgroup has a seam retraction, but P does not, has

    n = 1 + p(p+1).

At equality the entire action is forced up to the effective quotient: one fixed point and the p+1 actions of F_p² on its p-point line quotients. Thus the minimum **faithful** action has symmetry group exactly C_p². The cyclic requirement says every cyclic subgroup, not just the order-p subgroups of a group of higher exponent.

## Proof

By the [Sylow seam criterion](https://github.com/eliottcassidy2000/math/blob/277bafb76b8ead25864eec77c50890476ffca47f/research/hardy-project-zeros-regular-seam-sylow-splitting.md), P fixes just one vertex, since n is 1 modulo p and it has no fixed edge. A cyclic subgroup splits precisely when its generator fixes another vertex as well. Therefore the stabilizers occurring on moving orbits, including their conjugates, cover P.

For each moving orbit choose a representative stabilizer L and one maximal subgroup M containing L. Maximal subgroups of a finite p-group are normal of index p, so M contains every conjugate of L on that orbit. Thus the selected maximal subgroups already cover P. A cover by these subgroups needs at least p+1 distinct members: after taking the first M_1, each distinct M_i can cover only |P|(p−1)/p² points outside M_1, since the intersection has index p². There are |P|(p−1)/p points outside M_1. Each moving orbit costs at least p vertices; this proves the lower bound.

At equality there are p+1 moving orbits of size p and no repeated stabilizer. The stabilizers are the maximal subgroups themselves. The pieces M_i outside M_1 are disjoint, since they use the full covering budget. For i,j≥2 their intersection therefore lies in M_1. All pairwise intersections have index p², so for any distinct i,j≥2 we have M_i∩M_j=M_i∩M_1=M_j∩M_1. Thus all stabilizers contain the same index-p² subgroup N, and P/N is elementary abelian of rank two (map it into P/M_1 × P/M_2). The effective action is exactly the set of p+1 line quotients. Conversely every nonzero point of this quotient lies in one line, and only zero lies in all, giving the cyclic and joint properties. There is an actual bad centering prime here: degree 2 is realizable by an n-cycle and the centering denominator is p(p+1)/2.

For p=3, n=13 really is first, and the four test orbits are the four directions of the affine plane over F₃. This is the same incidence distinction as passing every named local rank read but failing a joint comparison; it does not assert a global shtuka retraction.
