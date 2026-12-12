# The first radix predicts hole density when later CRT scales separate

This continues [the ordered unit-sum cycle](hadamard_ordered_crt_cycle_odd_even_fiber_bound_20261212.md), generalizing the binary-anchor observation that the visible hole count and the hidden carry are different. For p_0<…<p_(r−1) pairwise coprime odd radices, use the cycle x_i+x_(i−1)≡y_i (mod p_i). Sample the y coordinates uniformly. Let E=Σ_(j≥2) p_(j−1)/p_j, and let δ be the residue p_1/2 in {1,…,p_0−1} modulo p_0.

**Odd r:** the missing-output fraction is

    δ(p_0−δ)/(p_0 p_1) + error of absolute value at most E.

**Even r:** the reached-output fraction is

    1/p_0 + (p_0−1)/(p_0 p_1) + error of absolute value at most E.

These estimates are useful for strongly separated later radices. They show that even with identical order/precedence data, the first unit residue controls a genuine count in odd length. In even length the leading count instead forgets that unit residue.

## Coupling to one possible wrap

Choose y_1 first and propagate all p_0 seeds together. At each later step j the previous images lie in [0,p_(j−1)−1]. With probability at least 1−p_(j−1)/p_j the threshold y_j is above that whole range, so the step is one simultaneous affine reflection with no wrap. By a union bound the probability of failing this test somewhere is at most E. Compare to a virtual process that always applies these reflections after the first step. On the good event the fiber-gap or occupancy flag agrees for every y_0, giving the stated uniform error bound.

The first step has no split for y_1≥p_0−1. Otherwise its threshold splits the seeds at t=y_1+1, 1≤t≤p_0−1. In odd length, after the common reflections and rescaling by the inverse of 2, the two branches contribute

    [0,t−1] and [t,p_0−1]−δ modulo p_0.

The number of holes equals the overlap (both branches have size equal to their seed intervals). Summed over t, an overlap occurs when a pair j,j−δ in the second and first intervals crosses that cut without wrap. There are p_0−δ choices of j and δ such cuts for each; a wrapped pair has the opposite order and contributes none. Hence the exact summed overlap is δ(p_0−δ). In even length the closing slope is zero and the two constants differ by the unit p_1; a split yields two distinct outputs, no split yields one. These give the virtual probabilities above.

A complementary lower-cost bound needs no separation assumption. The fraction of all partial targets that **never split the seed interval** is exactly ∏_(j=1)^(r−1)(1−(p_0−1)/p_j): conditional on no earlier split, the images occupy a contiguous interval with p_0 points and there are exactly p_0−1 thresholds between them. At every such prefix an odd cycle has no holes and an even cycle fills just one output. In particular even cycles can lose nearly 1−1/p_0 of all output labels while all proper quotient projections remain exactly uniform.
