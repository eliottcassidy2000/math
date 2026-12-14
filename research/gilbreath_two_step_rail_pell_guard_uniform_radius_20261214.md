# A two-step Pell envelope for perturbations of extreme Gilbreath tapes

[Hadamard's two-rail defect chart](https://github.com/eliottcassidy2000/math/blob/a66c17861705d6d2f382dc0f0e95ec0bb4b192b8/research/gilbreath_two_rail_fold_exact_defect_and_guarded_linearization_20261214.md) gives the exact finite radius for any specified tape after its predicted defects are known. Uniformly over all top extreme bit tapes and all top perturbations bounded by one, a useful **two-step** bound on those predicted defects grows at rate at most sqrt(1+sqrt(2)) per row, rather than the binomial 2 per row or the one-step Fibonacci envelope. This is for the no-overflow prediction, not a bound on the ordinary prime-gap array.

Keep the unperturbed Pascal rail bits α. Predicted inward distances take the absolute difference at equal rails and add at opposite rails. Suppose all rail-zero defects in one row are at most A and all rail-one defects at most B. We can take A≤B in the initial and all propagated bounds, regardless of the observed rows.

## Three top neighbors give a stronger exact local gate

Write the three consecutive defects as a,b,c, and their rails as u,v,w. After two updates, the outside parity is u XOR w. If u=w, both intermediate rails agree. When v also equals u, the new defect satisfies

    ||a−b|−|b−c|| ≤ |a−c|.

When v is opposite, the corresponding expression is |(a+b)−(b+c)|=|a−c|. Thus in either case the middle defect does not increase a rail-zero grandchild's envelope. Its bound is max(A,B)=B.

If u≠w, v agrees with one of its two neighbors. If it agrees with u the output defect is

    |a−b|+b+c = c+max(a,2b−a).

It is at most 2 times the bound of the repeated rail plus the bound of the other rail. Reflection gives exactly the same statement when v agrees with w. Thus the rail-one bound is max(2A+B,A+2B)=A+2B.

Consequently, for either parity of the starting depth,

    (A_(t+2), B_(t+2)) ≤ (B_t, A_t+2 B_t)

is a valid monotone envelope. As a one-block inequality this is sharp if all that is known is separate upper bounds for three independent defects of the chosen rails: for rail one take a=0 and the repeated middle b and the opposite last c at their bounds; for rail zero take one outer value zero and the other at its bound. This does **not** establish global sharpness on a common initial tape, where adjacent defects are correlated.

## Uniform guard scale

Let λ=1+sqrt(2). The vector (1,λ) is a positive eigenvector for the two-step map, with eigenvalue λ. Top bounds (1,1), and the ordinary first-row bounds (1,2), both lie below (1,λ). Hence at depth t every predicted defect is at most λ^(floor(t/2)+1). In particular for a horizon T and cap M, the sufficient tape-independent condition

    ε < M/[2 λ^(floor(T/2)+1)]

guarantees every observed Pascal rail is unchanged by inward perturbations of size at most ε. The actual-tape certificate may be much larger, because it retains cancellations that even this two-step envelope does not see. The spectral number here is the Pell growth of a two-state bounding matrix, not a claim that actual integer prime gaps follow a Pell orbit.

The location of the improvement is exact: the rail-zero two-step cancellation uses the same middle ancestor in both adjacent cones. Bounding each cone independently would erase that shared information. Any sharper uniform rate must use a longer overlap register or restrictions on which maximizers arise from the same top tape.
