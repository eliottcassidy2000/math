# A mixed stress that no pair of charts can see

This extends [the two-chart affine seam calculation](https://github.com/eliottcassidy2000/math/blob/56ac15252721724c1456d851e9f0f950701e9a68/research/absolute-shtuka-stress-gluing-affine-seam.md). Work over R. Suppose k complete straight-edge charts meet exactly in their common complete seam on m marked points. Write U_i for the translation space of chart i, L for the seam's direction space (dimension h), and V_i=U_i/L inside the common ambient quotient. Let D be the space of affine dependencies on the seam points; dim D=m-h-1. There is a natural isomorphism

    stress(union) / sum_i stress(chart i)
        ≅ D ⊗ ker( direct_sum_i V_i → sum_i V_i ),

where the arrow sums the vectors. In particular the dimension is (m−h−1)(sum_i dim V_i−dim(sum_i V_i)). Even for two charts the factor involving the normals is the dimension of their intersection, not necessarily the ambient normal dimension.

## Proof

Assign the common seam edges to any chart to restrict a union stress to chart edge weights. Each restriction produces a force at the seam only, with zero total force and zero total moment. Modulo L, these conditions say separately that each coordinate of the normal forces is an affine dependency, giving the class in D⊗V_i. The classes sum to zero. Moving a seam edge to another chart affects only the tangential force, hence the class is independent of assignment and vanishes for a sum of local stresses.

Conversely, split each U_i=L⊕N_i arbitrarily and lift a tuple of normal classes to loads with values in N_i. The affine-dependency condition guarantees balance and zero moment in each chart: for each elementary tensor, it says both sum of coefficients and coefficient-weighted sum of positions vanish. The sum of these lifts at every seam vertex lies in L and is itself balanced with zero moment. Subtract this total from one chart to make the forces cancel exactly. Every balanced zero-moment load on an affinely spanning complete chart can be realized by edge weights, since the orthogonal complement of its rigidity image is given by the infinitesimal rigid motions. This gives a union stress. If all normal classes are zero, all the intermediate loads are instead tangential; realize each on the complete seam and subtract. The realizing seam weights sum to a seam stress, which belongs to the sum of chart stresses. This proves exactness.

## Concrete three-way witness

Put seam vertices at −e_x, 0, e_x, and take one additional vertex in each of the directions e_y, e_z, e_y+e_z. The three charts are planar K4s. Their normal lines are pairwise distinct, so any two charts have no mixed stress. The three together have exactly one mixed dimension, from e_y+e_z−(e_y+e_z)=0 in the normal register, with the parenthesized term the third chart direction. On the three edges from each chart's apex to the seam, put weights (1,−2,1) in charts 1 and 2 and their negatives in chart 3. Each apex is balanced. The seam's leftover tangential loads are (e_x,0,−e_x) in the convention force at u = weight times (v−u); add weight −1/2 to its end-to-end edge to cancel. No sum of local stresses has those nonzero normal classes. This is a literal witness, not just a dimension argument.

This uses the [shared-witness archive principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md): every pair may pass while a common seam still requires one new degree of freedom. Arbitrary orientations of the named tournament arcs give the same equilibrium test. No claim of arithmetic gluing.
