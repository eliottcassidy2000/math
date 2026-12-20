# The exact two-read adaptive advantage on any binary broadcast star

This closes the global upper bound left open in the [reflected-family construction](https://github.com/eliottcassidy2000/math/blob/6d226aa314d2c752885169d2ef37c149d03fe94c/research/cauchy-broadcast-asymmetric-two-read-feedback.md), and allows unequal stand-alone strengths unlike [Hadamard's equal-strength example](https://github.com/eliottcassidy2000/math/blob/57eca9fd37250c1378f83a2cc0f34dd1846ad747/research/hadamard-broadcast-two-read-asymmetric-star-equal-single-strength.md).

For a fair binary root and any number of conditionally independent binary leaves, the largest possible two-read feedback advantage over the best fixed pair is exactly

    (3−2sqrt(2))/2 = 0.085786… .

It is attained by one symmetric first leaf and two reflected one-sided leaves. With strictly positive transitions the same number is a supremum, but cannot be attained. This is for a star, not arbitrary conditionally dependent leaves in deeper trees.

## Upper bound

A deterministic policy suffices; randomization only averages deterministic policies. Let A be its first leaf; interchange its output labels so x=P(A=1|0)≤y=P(A=1|1), and put d=y−x. The Bayes decision based on A alone has success (1+d)/2. The policy uses B on A=0 and C on A=1. If the same leaf is used twice across the branches it is just a fixed pair, so take B,C distinct. Put t_B,t_C for their respective channel contrasts (absolute differences of their probabilities of output 1 under the two roots), and t=max(t_B,t_C). Relabel each leaf's outputs separately so its probability of 1 increases with the root.

Write g_0,g_1 for the unconditional contributions to the success improvement over using A alone, in the two branches. Given A=0, only B=1 can switch the decision to root 1. If B has probabilities u,v, the improvement is max(0,(1−y)v−(1−x)u)/2, at most (1−y)t_B/2 by conditional independence. Likewise g_1≤x t_C/2. The fixed pair AB gets at least the g_0 improvement; AC gets at least g_1. Thus the advantage G over the best fixed pair satisfies

    G ≤ min(g_0,g_1) ≤ (1−d)t/4.

The best fixed pair also scores at least (1+t)/2, since it may ignore one leaf and keep the stronger of B,C. The adaptive policy's score is at most (1+d)/2+(1−d)t/2 by the preceding branch bounds. Subtracting yields

    G ≤ d(1−t)/2.

For fixed d the smaller bound is maximized where they cross, at t=2d/(1+d). This leaves d(1−d)/(2(1+d)), maximized uniquely at d=sqrt(2)−1, with value (3−2sqrt(2))/2. For attaining equality, the first inequality forces x=1−y; both branch bounds then force t_B=t_C=t, B to have no false positive, and C to have no false negative. Thus strictly positive transitions cannot attain the bound.

## Witness

Take A symmetric with accuracy 1/sqrt(2), B=(0,2−sqrt(2)), C=(sqrt(2)−1,1), writing each channel by its probability of output 1 under roots 0 and 1 respectively. The fixed pairs all tie and the conditional choice attains both upper bounds by the explicit [branch formulas](https://github.com/eliottcassidy2000/math/blob/6d226aa314d2c752885169d2ef37c149d03fe94c/research/cauchy-broadcast-asymmetric-two-read-feedback.md#exact-optimization-of-a-reflected-channel-family). Perturb the zero/one entries toward the interior for the strict-positive supremum. Additional leaves cannot raise the upper bound, since a two-read policy ever uses at most those three; three leaves already realize it.

The result gives a specific way to locate the role of symmetry in the [three-read symmetric theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md): the two one-sided branch probabilities may be complementary even with the same prior, but the fixed observer can always fall back to the stronger single-channel contrast. The two bounds balance exactly.
