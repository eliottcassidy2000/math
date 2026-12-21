# Positive ties at bounded depth, one local block per affine relation

For an affine relation on distinct Euclidean labels, encode its positive and negative coefficients as distinct dyadic lists A and B with common image. If the primitive positive coefficient mass is S, both lists can have depth h=ceil(log₂ S), by padding to denominator 2^h with the same label. Put M=(A+B)/2 at depth h+1. Choose a single point label P whose image differs from the common image of A and B. Such a label exists because the drawing has distinct points.

Record two ties at P: equal lengths to A and M, and equal lengths to B and M. They are positive in the given drawing. The questions pass Participation in [Space From Reason Alone](https://hexagonmath.org/pdf/2612.05419v1): the relation needs at least three labels, so the union of the supports of A and B, hence the support of M, has size at least three. Both A and B have support of size at least two when their common image equals no label among their singleton supports with the required representative. More directly, if A is a singleton then its label differs from P (their images differ), and M contains a third label; the same argument applies to B. For a nonsingleton A or B choose a representative other than P and then choose a third from M. P, M and the compared alternative are distinct as participants since P differs in image and A≠B as lists.

In any realization, the exact midpoint identity gives

    ||P−A||²+||P−B||²−2||P−M||² = (1/2)||A−B||².

Both ties force the left side zero. This certifies the relation without a globally supported subject or an unbounded common denominator. Run it for a basis of r independent rational relations to use 2r positive ties at depth at most one more than the largest direct address depth.

Apply it to the [Moore endpoint projector basis](https://github.com/eliottcassidy2000/math/blob/3dbc861da7c8d5d3c8e7c012d53e2885ac42c03e/research/moore-dynkin-endpoint-affine-relations-63-64.md). Conditionally for degree 57, the smaller relations have mass 63, so depth seven still suffices using positive ties only (3040 or 3458 ties at the two endpoints). The [r+1 construction](https://github.com/eliottcassidy2000/math/blob/4f5c2a99e3dcb70f0ae988f28962dca5a4e8065a/research/euler-space-from-reason-positive-ties-sharp.md) optimizes total ties instead. Whether one can achieve both budgets in the same construction is not settled by either argument.
