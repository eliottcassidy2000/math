# Exact one-bit tradeoff for the four-color surface decoder

Use the [single A4 palette](https://github.com/eliottcassidy2000/math/blob/4eb2ea60d4a059b05b0b30dbd92042a93c4ac806/research/hadamard-gilbreath-four-color-one-moment-surface-decoder.md), now keep each fixed-color count z separately. Fix the common number F of faces. A comparison of orientable and nonorientable surfaces of the same Euler characteristic is called the orientation comparison. A comparison within the same orientability with different Euler characteristics is called the Euler comparison.

One bit per face can preserve either comparison's full total variation, but cannot preserve both. Among one-bit banks that preserve full Euler total variation, the largest retained fraction of orientation total variation is exactly (3/4)^F. Conversely any bank preserving full orientation total variation has zero Euler total variation. Channels may vary by face and may be randomized independently.

## Exact three-output decomposition

Order the count alphabet (4,0,1). Under independent uniform returns its marginal is u=(1,3,8)/12. For the real degree-three character ρ and either complex linear character ξ, define the signed vector entries as E[1{z=j} χ(return)]. These are

    v = (1/4,−1/4,0),      w = (1/12,1/4,−1/3).

Apply the mixed-face gluing formula to a product of local count indicators. The full joint law, as a vector indexed by count words, is exactly

    u^⊗F + 3^(χ−F) v^⊗F + 2·1[orientable] w^⊗F.

The ξ and conjugate ξ have equal projected vectors since the count cannot distinguish the two inverse 3-cycle classes. Thus the full orientation TV is (2/3)^F; the full Euler TV is |3^(χ₁−F)−3^(χ₂−F)|/(2^(F+1)).

## Local equality conditions

Write b(4),b(0),b(1) for the probabilities of output 1 from a one-bit channel. A zero-mass vector a becomes the two-vector (−b·a,b·a). Independent local channels take the difference tensor to the tensor of these projected vectors, so the TV retention is the product of local norm ratios.

For orientation, equality in ||w||₁=2/3 requires routing the entire positive support (4,0) to one output, and the negative support (1) to the other. Consequently b(4)=b(0), so the projected v is zero. For Euler, equality in ||v||₁=1/2 requires b(4) and b(0) be opposite endpoints of [0,1]. Orient the bit so b(4)=1 and b(0)=0. Then b·w=1/12−b(1)/3, whose maximum absolute value is 1/4. This is attained at b(1)=1, i.e. testing z≠0 (or its complement). The retained orientation norm fraction is (1/2)/(2/3)=3/4 at every face. These claims hold even with randomization; the equality conditions apply at each face individually.

In particular, the two deterministic singleton tests z=1 and z=0 achieve the two endpoints. The result strengthens the distinction between a sufficient read for identifiability and a sufficient read for statistical distance. It concerns only the finite model.

## Entire randomized Pareto frontier

Let t=|b(4)−b(0)| be the Euler retention at a face. Its orientation retention is |b(4)+3b(0)−4b(1)|/4, at most 1−t/4: for fixed difference t, the weighted sum of the first two entries is within [t,4−t]. Equality is achieved by b(4)=1−t, b(0)=1, b(1)=0. If the desired bank Euler retention is R, then the exact maximal orientation retention is

    (1−R^(1/F)/4)^F,   0≤R≤1.

For R>0 use the concavity of x ↦ log(1−exp(x)/4) on x≤0 and apply Jensen to x_i=log t_i with Σ x_i=log R. Set every t_i=R^(1/F) to attain equality. At R=0 take t_i=0 at every face. Thus equal, independent randomization is optimal for any interior tradeoff; concentrating the compromise on a few faces cannot do better.
